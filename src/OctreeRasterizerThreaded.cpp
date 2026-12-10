#include "openu/OctreeRasterizer.hpp"
#include "CullingThreadpool.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <vector>

namespace openu {

// Defined in OctreeRasterizer.cpp. Use the same grid-occupancy test as the
// non-threaded portal traversal when selecting the camera's current cell.
bool posInCell(const CompiledGraphNode& cell, const Vec3& cameraPos);

namespace {

std::array<Vec3, 8> threadedCorners(const AABB& b) {
    return {{{b.min.x, b.min.y, b.min.z}, {b.max.x, b.min.y, b.min.z},
             {b.min.x, b.max.y, b.min.z}, {b.max.x, b.max.y, b.min.z},
             {b.min.x, b.min.y, b.max.z}, {b.max.x, b.min.y, b.max.z},
             {b.min.x, b.max.y, b.max.z}, {b.max.x, b.max.y, b.max.z}}};
}

ClipVertex threadedTransform(const Vec3& p, const Mat4& m) {
    return {m.m[0]*p.x+m.m[4]*p.y+m.m[8]*p.z+m.m[12],
            m.m[1]*p.x+m.m[5]*p.y+m.m[9]*p.z+m.m[13],
            m.m[2]*p.x+m.m[6]*p.y+m.m[10]*p.z+m.m[14],
            m.m[3]*p.x+m.m[7]*p.y+m.m[11]*p.z+m.m[15]};
}

Frustum threadedFrustum(const Mat4& clip) {
    Frustum f;
    f.planes[0].normal = Vec3(clip.m[3]+clip.m[0], clip.m[7]+clip.m[4], clip.m[11]+clip.m[8]); f.planes[0].d = clip.m[15]+clip.m[12];
    f.planes[1].normal = Vec3(clip.m[3]-clip.m[0], clip.m[7]-clip.m[4], clip.m[11]-clip.m[8]); f.planes[1].d = clip.m[15]-clip.m[12];
    f.planes[2].normal = Vec3(clip.m[3]+clip.m[1], clip.m[7]+clip.m[5], clip.m[11]+clip.m[9]); f.planes[2].d = clip.m[15]+clip.m[13];
    f.planes[3].normal = Vec3(clip.m[3]-clip.m[1], clip.m[7]-clip.m[5], clip.m[11]-clip.m[9]); f.planes[3].d = clip.m[15]-clip.m[13];
    f.planes[4].normal = Vec3(clip.m[3]+clip.m[2], clip.m[7]+clip.m[6], clip.m[11]+clip.m[10]); f.planes[4].d = clip.m[15]+clip.m[14];
    f.planes[5].normal = Vec3(clip.m[3]-clip.m[2], clip.m[7]-clip.m[6], clip.m[11]-clip.m[10]); f.planes[5].d = clip.m[15]-clip.m[14];
    for (auto& p : f.planes) {
        const float len = std::sqrt(p.normal.x*p.normal.x+p.normal.y*p.normal.y+p.normal.z*p.normal.z);
        if (len > 0.0f) { p.normal=p.normal/len; p.d/=len; }
    }
    return f;
}

bool threadedIntersects(const AABB& box, const Frustum& f) {
    const Vec3 center=box.center(), ext=(box.max-box.min)*0.5f;
    for (const auto& p : f.planes) {
        const float radius=ext.x*std::abs(p.normal.x)+ext.y*std::abs(p.normal.y)+ext.z*std::abs(p.normal.z);
        if (p.distance(center) < -radius) return false;
    }
    return true;
}

bool projectedRect(const AABB& box, const Mat4& clip,
                   float& xmin, float& ymin, float& xmax, float& ymax, float& nearestW) {
    xmin=ymin=std::numeric_limits<float>::infinity(); xmax=ymax=-std::numeric_limits<float>::infinity(); nearestW=std::numeric_limits<float>::infinity();
    bool front=false, behind=false;
    for (const Vec3& p : threadedCorners(box)) {
        const ClipVertex q=threadedTransform(p,clip);
        if (q.w>0.0001f) {
            front=true; xmin=std::min(xmin,q.x/q.w); xmax=std::max(xmax,q.x/q.w);
            ymin=std::min(ymin,q.y/q.w); ymax=std::max(ymax,q.y/q.w); nearestW=std::min(nearestW,q.w);
        } else behind=true;
    }
    if (!front) return false;
    if (behind) { xmin=ymin=-1.0f; xmax=ymax=1.0f; nearestW=0.0001f; }
    return true;
}

constexpr unsigned int threadedBoxIndices[] = {
    0,1,2, 1,3,2, 4,6,5, 5,6,7, 0,4,1, 1,4,5,
    2,3,6, 3,7,6, 0,2,4, 2,6,4, 1,5,3, 3,5,7
};

void markSubtree(const CompiledOctree& tree, NodeId id, bool visited) {
    if (id==InvalidNode || id>=tree.nodeCount()) return;
    CompiledNode& node=const_cast<CompiledNode&>(tree.node(id));
    if (node.visited==visited) return;
    node.visited=visited;
    if (node.children[0]==InvalidNode) return;
    for (NodeId child : node.children) if (child!=InvalidNode) markSubtree(tree,child,visited);
}

void queueNode(CullingThreadpool& pool, const CompiledOctree& tree, NodeId id,
               const Vec3& camera, const Frustum& frustum, const Mat4& clip,
               bool throughPortal, float portalDistance) {
    if (id==InvalidNode || id>=tree.nodeCount()) return;
    CompiledNode& node=const_cast<CompiledNode&>(tree.node(id));
    if (node.visited || !threadedIntersects(node.bounds,frustum)) return;

    if (throughPortal) {
        float xmin,ymin,xmax,ymax,nearestW;
        if (!(portalDistance<=100.0f ||
              (projectedRect(node.bounds,clip,xmin,ymin,xmax,ymax,nearestW) &&
               pool.TestRectAgainstPortalBuffer(xmin,ymin,xmax,ymax)))) return;
    }

    if (!node.boundpointsind.empty()) {
        if (!node.boundlodcount.empty()) {
            const Vec3 d=camera-node.bounds.center();
            const float dist=std::sqrt(d.x*d.x+d.y*d.y+d.z*d.z)-(node.bounds.max.x-node.bounds.min.x)*0.5f;
            unsigned int lod=0;
            if (node.boundlodcount.size()>=2) {
                lod=0;//std::min(static_cast<unsigned int>(std::max(0.0f,0.1f*dist)*2.0f),
                       //      static_cast<unsigned int>(node.boundlodcount.size()-2));
                const unsigned int begin=node.boundlodcount[lod], end=node.boundlodcount[lod+1];
                if (begin!=end) {
                    pool.SetMatrix(clip.m);
                    pool.SetVertexLayout(MaskedOcclusionCulling::VertexLayout(12,4,8));
                    pool.RenderTriangles(reinterpret_cast<const float*>(node.boundpointsvert.data()),
                                         node.boundpointsind.data()+begin,
                                         static_cast<int>((end-begin)/3),
                                         MaskedOcclusionCulling::BACKFACE_CCW,
                                         MaskedOcclusionCulling::CLIP_PLANE_ALL);
                }
            }
        }
        markSubtree(tree,id,true);
        return;
    }

    if (node.children[0]==InvalidNode) {
        if (node.occupied) {
            const auto points=threadedCorners(node.bounds);
            std::array<ClipVertex,8> vertices{};
            for (size_t i=0;i<points.size();++i) vertices[i]=threadedTransform(points[i],clip);
            pool.SetMatrix(nullptr);
            pool.SetVertexLayout(MaskedOcclusionCulling::VertexLayout(16,4,12));
            pool.RenderTriangles(reinterpret_cast<const float*>(vertices.data()),threadedBoxIndices,12,
                                 MaskedOcclusionCulling::BACKFACE_NONE,MaskedOcclusionCulling::CLIP_PLANE_NONE);
        }
        node.visited=true;
        return;
    }

    float xmin,ymin,xmax,ymax,nearestW;
    if (!projectedRect(node.bounds,clip,xmin,ymin,xmax,ymax,nearestW)) return;
    pool.Flush();
    if (pool.TestRect(xmin,ymin,xmax,ymax,std::max(0.001f,nearestW))!=MaskedOcclusionCulling::VISIBLE) return;

    node.visited=true;
    const Vec3 center=node.bounds.center();
    std::uint8_t nearChild=0;
    if (camera.x>=center.x) nearChild|=1;
    if (camera.y>=center.y) nearChild|=2;
    if (camera.z>=center.z) nearChild|=4;
    for (std::uint8_t i=0;i<8;++i) {
        NodeId child=node.children[i^nearChild];
        if (child!=InvalidNode) queueNode(pool,tree,child,camera,frustum,clip,throughPortal,portalDistance);
    }
}

void drawPortal(CullingThreadpool& pool, const CompiledPortal& portal,
                const Mat4& clip, const Frustum& frustum) {
    if (!threadedIntersects(portal.bounds,frustum) || portal.boundpointsind.empty()) return;
    float xmin,ymin,xmax,ymax,nearestW;
    if (!projectedRect(portal.bounds,clip,xmin,ymin,xmax,ymax,nearestW)) return;
    pool.Flush();
    if (nearestW>=0.001f &&
        pool.TestRect(xmin,ymin,xmax,ymax,std::max(0.001f,nearestW))!=MaskedOcclusionCulling::VISIBLE) return;

    pool.SetMatrix(clip.m);
    pool.SetVertexLayout(MaskedOcclusionCulling::VertexLayout(12,4,8));
    pool.RenderTrianglesToPortalBuffer(reinterpret_cast<const float*>(portal.boundpointsvert.data()),
                                       portal.boundpointsind.data(),
                                       static_cast<int>(portal.boundpointsind.size()/3),
                                       MaskedOcclusionCulling::BACKFACE_NONE,
                                       MaskedOcclusionCulling::CLIP_PLANE_NEAR);
}

void axisOrderFromPivot(int pivot,int dim,std::vector<int>& out) {
    out.reserve(dim);
    for (int i=pivot;i<dim;++i) out.push_back(i);
    for (int i=pivot-1;i>=0;--i) out.push_back(i);
}

} // namespace

void OctreeRasterizer::renderFrontToBack(CullingThreadpool& pool,const CompiledOctree& tree,const ViewPoint& view) {
    pool.SetBuffer(moc_); pool.ClearBuffer(); pool.SetNearClipPlane(0.0001f);
    if (tree.nodeCount()==0) return;
    for (NodeId i=0;i<tree.nodeCount();++i) const_cast<CompiledNode&>(tree.node(i)).visited=false;
    const Mat4 clip=view.worldToClip(); const Frustum frustum=threadedFrustum(clip);
    // The pool starts suspended; wake workers before RenderTriangles can fill
    // its bounded queue and block the traversal thread.
    pool.WakeThreads();
    queueNode(pool,tree,0,view.cameraPosition(),frustum,clip,false,-1.0f);
    pool.Flush();
    pool.SuspendThreads();
}

void OctreeRasterizer::renderFrontToBack(CullingThreadpool& pool,CompiledGraph& graph,
                                         const CompiledOctree& tree,const ViewPoint& view) {
    pool.SetBuffer(moc_); pool.ClearBuffer(); pool.SetNearClipPlane(0.0001f);
    if (tree.nodeCount()==0 || graph.cellCount()==0) return;

    const Mat4 clip=view.worldToClip();
    const Frustum frustum=threadedFrustum(clip);
    const Vec3 camera=view.cameraPosition();

    for (NodeId i=0;i<tree.nodeCount();++i) const_cast<CompiledNode&>(tree.node(i)).visited=false;

    // Keep camera-cell selection and transitions in step with the
    // non-threaded portal traversal: use posInCell(), not just AABB overlap.
    GraphNodeId start=graph.currentcellid;
    if (start==InvalidGraphNode) {
        for (GraphNodeId i=0;i<graph.cellCount();++i) {
            if (posInCell(graph.cell(i),camera)) { start=i; break; }
        }
    } else if (start>=graph.cellCount() || !posInCell(graph.cell(start),camera)) {
        GraphNodeId newCurrent=InvalidGraphNode;
        if (start<graph.cellCount()) {
            const CompiledGraphNode& currentCell=graph.cell(start);
            for (PortalId portalId : currentCell.portalpointers) {
                if (portalId>=graph.portals().size()) continue;
                const CompiledPortal& portal=graph.portal(portalId);
                for (GraphNodeId linked : portal.link) {
                    if (linked<graph.cellCount() && posInCell(graph.cell(linked),camera)) {
                        newCurrent=linked;
                        break;
                    }
                }
                if (newCurrent!=InvalidGraphNode) break;
            }
        }
        if (newCurrent==InvalidGraphNode) {
            for (GraphNodeId i=0;i<graph.cellCount();++i) {
                if (posInCell(graph.cell(i),camera)) { newCurrent=i; break; }
            }
        }
        start=newCurrent;
    }
    if (start==InvalidGraphNode || start>=graph.cellCount()) { pool.Flush(); return; }
    graph.currentcellid=start;

    // Keep workers running throughout traversal so bounded render-job
    // submission cannot stall while the main thread is performing culling.
    pool.WakeThreads();

    struct BFSTask { GraphNodeId cell; float distance; bool operator>(const BFSTask& o) const { return distance>o.distance; } };
    std::priority_queue<BFSTask,std::vector<BFSTask>,std::greater<BFSTask>> pending;
    std::vector<uint8_t> visited(graph.cellCount(),0);
    pending.push({start,-1.0f});

    while (!pending.empty()) {
        BFSTask task=pending.top(); pending.pop();
        if (task.cell>=graph.cellCount() || visited[task.cell]) continue;
        visited[task.cell]=1; graph.cell(task.cell).visited=true;
        const CompiledGraphNode& cell=graph.cell(task.cell);

        const size_t dx=cell.gridDims[0],dy=cell.gridDims[1],dz=cell.gridDims[2];
        if (dx&&dy&&dz) {
            int pivot[3];
            const float mins[3]={cell.bounds.min.x,cell.bounds.min.y,cell.bounds.min.z};
            const float maxs[3]={cell.bounds.max.x,cell.bounds.max.y,cell.bounds.max.z};
            const float cams[3]={camera.x,camera.y,camera.z};
            const size_t dims[3]={dx,dy,dz};
            for (int axis=0;axis<3;++axis) {
                const float extent=maxs[axis]-mins[axis];
                const float norm=extent>0.0f?(cams[axis]-mins[axis])/extent:0.0f;
                pivot[axis]=std::clamp(static_cast<int>(std::floor(norm*dims[axis])),0,static_cast<int>(dims[axis])-1);
            }
            std::vector<int> xs,ys,zs;
            axisOrderFromPivot(pivot[0],static_cast<int>(dx),xs);
            axisOrderFromPivot(pivot[1],static_cast<int>(dy),ys);
            axisOrderFromPivot(pivot[2],static_cast<int>(dz),zs);
            for (int z:zs) for (int y:ys) for (int x:xs) {
                const size_t index=static_cast<size_t>(x)+static_cast<size_t>(y)*dx+static_cast<size_t>(z)*dx*dy;
                if (index>=cell.octGrid.size()) continue;
                NodeId nodeId=cell.octGrid[index];
                if (nodeId!=InvalidNode) queueNode(pool,tree,nodeId,camera,frustum,clip,
                                                   task.distance>=0.0f,task.distance);
            }
        }

        pool.Flush();
        for (PortalId portalId : cell.portalpointers) {
            if (portalId>=graph.portals().size()) continue;
            const CompiledPortal& portal=graph.portal(portalId);
            if (!threadedIntersects(portal.bounds,frustum)) continue;

            GraphNodeId next=InvalidGraphNode;
            for (GraphNodeId linked : portal.link)
                if (linked<graph.cellCount() && linked!=task.cell) { next=linked; break; }
            if (next==InvalidGraphNode || visited[next]) continue;

            pool.ClearPortalBuffer();
            drawPortal(pool,portal,clip,frustum);

            float xmin,ymin,xmax,ymax,nearestW;
            if (projectedRect(portal.bounds,clip,xmin,ymin,xmax,ymax,nearestW)) {
                //pool.Flush();
                if (pool.TestRectAgainstPortalBuffer(xmin,ymin,xmax,ymax))
                    pending.push({next,std::max(100.0f,nearestW)});
            }
        }
    }

    for (GraphNodeId i=0;i<graph.cellCount();++i) graph.cell(i).visited=false;
    pool.Flush();
    pool.SuspendThreads();
}

} // namespace openu
