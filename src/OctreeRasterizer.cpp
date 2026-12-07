#include "openu/OctreeRasterizer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_set>
#include <vector>

#include "MaskedOcclusionCulling.h"
#include <iostream>
#include <string.h>

using namespace std;
namespace openu {
namespace {

std::array<Vec3, 8> corners(const AABB& b) {
    return {{{b.min.x,b.min.y,b.min.z}, {b.max.x,b.min.y,b.min.z}, {b.min.x,b.max.y,b.min.z}, {b.max.x,b.max.y,b.min.z},
             {b.min.x,b.min.y,b.max.z}, {b.max.x,b.min.y,b.max.z}, {b.min.x,b.max.y,b.max.z}, {b.max.x,b.max.y,b.max.z}}};
}

ClipVertex transform(const Vec3& p, const Mat4& m) {
    return {
        m.m[0]*p.x + m.m[4]*p.y + m.m[8]*p.z + m.m[12],
        m.m[1]*p.x + m.m[5]*p.y + m.m[9]*p.z + m.m[13],
        m.m[2]*p.x + m.m[6]*p.y + m.m[10]*p.z + m.m[14],
        m.m[3]*p.x + m.m[7]*p.y + m.m[11]*p.z + m.m[15]
    };
}

Frustum extractFrustum(const Mat4& clip) {
    Frustum frustum;
    // Left
    frustum.planes[0].normal = Vec3(clip.m[3 +4* 0] + clip.m[0 +4* 0], clip.m[3 +4* 1] + clip.m[0 +4* 1], clip.m[3 +4* 2] + clip.m[0 +4* 2]);
    frustum.planes[0].d      = clip.m[3 +4* 3] + clip.m[0 +4* 3];
    // Right
    frustum.planes[1].normal = Vec3(clip.m[3 +4* 0] - clip.m[0 +4* 0], clip.m[3 +4* 1] - clip.m[0 +4* 1], clip.m[3 +4* 2] - clip.m[0 +4* 2]);
    frustum.planes[1].d      = clip.m[3 +4* 3] - clip.m[0 +4* 3];
    // Bottom
    frustum.planes[2].normal = Vec3(clip.m[3 +4* 0] + clip.m[1 +4* 0], clip.m[3 +4* 1] + clip.m[1 +4* 1], clip.m[3 +4* 2] + clip.m[1 +4* 2]);
    frustum.planes[2].d      = clip.m[3 +4* 3] + clip.m[1 +4* 3];
    // Top
    frustum.planes[3].normal = Vec3(clip.m[3 +4* 0] - clip.m[1 +4* 0], clip.m[3 +4* 1] - clip.m[1 +4* 1], clip.m[3 +4* 2] - clip.m[1 +4* 2]);
    frustum.planes[3].d      = clip.m[3 +4* 3] - clip.m[1 +4* 3];
    // Near (-1 <= z in OpenGL homogenous space)
    frustum.planes[4].normal = Vec3(clip.m[3 +4* 0] + clip.m[2 +4* 0], clip.m[3 +4* 1] + clip.m[2 +4* 1], clip.m[3 +4* 2] + clip.m[2 +4* 2]);
    frustum.planes[4].d      = clip.m[3 +4* 3] + clip.m[2 +4* 3];
    // Far (z <= 1 ein OpenGL homogenous space)
    frustum.planes[5].normal = Vec3(clip.m[3 +4* 0] - clip.m[2 +4* 0], clip.m[3 +4* 1] - clip.m[2 +4* 1], clip.m[3 +4* 2] - clip.m[2 +4* 2]);
    frustum.planes[5].d      = clip.m[3 +4* 3] - clip.m[2 +4* 3];

    // Normalisation required for AABB frustum culling
    for (auto& plane : frustum.planes) {
        float invLength = 1.0f / std::sqrt(plane.normal.x * plane.normal.x +
                                           plane.normal.y * plane.normal.y +
                                           plane.normal.z * plane.normal.z);
        plane.normal.x *= invLength;
        plane.normal.y *= invLength;
        plane.normal.z *= invLength;
        plane.d        *= invLength;
    }

    return frustum;
}

bool aabbIntersectsFrustum(const AABB& box, const Frustum& frustum) {
    Vec3 center  = (box.max + box.min) * 0.5f;
    Vec3 extents = (box.max - box.min) * 0.5f;

    for (const auto& plane : frustum.planes) {
        // radius projection of AABB on plane normal
        float projectionRadius = extents.x * std::abs(plane.normal.x) +
                                 extents.y * std::abs(plane.normal.y) +
                                 extents.z * std::abs(plane.normal.z);

        if (plane.distance(center) < -projectionRadius) {
            return false;
        }
    }

    // Box visible
    return true;
}

//dirty approximation: return true only if a corners intersect frustum
bool aabbIntersectsFrustum(const AABB& box, const Mat4& clip) {
    for (const Vec3& p : corners(box)) {
        const ClipVertex q = transform(p, clip);
        if (q.w > 0.0f && std::abs(q.x) <= q.w && std::abs(q.y) <= q.w) return true;
    }
    return false;
}

bool projectBounds(const AABB& box, const Mat4& clip, float& xmin, float& ymin,
                   float& xmax, float& ymax, float& nearestW) {
    xmin = ymin = std::numeric_limits<float>::infinity();
    xmax = ymax = -std::numeric_limits<float>::infinity();
    nearestW = std::numeric_limits<float>::infinity();
    bool front = false, behind = false;
    for (const Vec3& p : corners(box)) {
        const ClipVertex q = transform(p, clip);
        if (q.w > 0.0f) {
            front = true;
            xmin = std::min(xmin, q.x / q.w); xmax = std::max(xmax, q.x / q.w);
            ymin = std::min(ymin, q.y / q.w); ymax = std::max(ymax, q.y / q.w);
            nearestW = std::min(nearestW, q.w);
        } else behind = true;
    }
    if (!front) return false;
    if (behind) { xmin = -1.0f; ymin = -1.0f; xmax = 1.0f; ymax = 1.0f; nearestW = 0.0001f; }
    return true;
}

const unsigned boxIndices[] = {0,1,2, 1,3,2, 4,6,5, 5,6,7, 0,4,1, 1,4,5,
                               2,3,6, 3,7,6, 0,2,4, 2,6,4, 1,5,3, 3,5,7};

} // namespace

OctreeRasterizer::OctreeRasterizer(unsigned width, unsigned height)
    : moc_(nullptr), width_(width), height_(height) {
    if (width == 0 || height == 0 || width % 8 != 0 || height % 4 != 0)
        throw std::invalid_argument("MaskedOcclusionCulling resolution must be width % 8 == 0 and height % 4 == 0");
    moc_ = MaskedOcclusionCulling::Create();
    MaskedOcclusionCulling::Implementation implementation = moc_->GetImplementation();
    switch (implementation) {
    case MaskedOcclusionCulling::SSE2: printf("Using SSE2 version\n"); break;
    case MaskedOcclusionCulling::SSE41: printf("Using SSE41 version\n"); break;
    case MaskedOcclusionCulling::AVX2: printf("Using AVX2 version\n"); break;
    case MaskedOcclusionCulling::AVX512: printf("Using AVX-512 version\n"); break;
    }
    moc_->SetResolution(width_, height_);
}

OctreeRasterizer::~OctreeRasterizer() {
    if (moc_) MaskedOcclusionCulling::Destroy(moc_);
}

std::vector<const OctreeNode*> OctreeRasterizer::visibleCells(const OcclusionOctree& tree, const ViewPoint& view) const {
    std::vector<const OctreeNode*> visible;
    std::unordered_set<const OctreeNode*> visited;
    std::vector<const OctreeNode*> frontier;
    auto pos = view.cameraPosition();
    const OctreeNode* start = tree.locate(pos);
    if (!start) return visible;
    frontier.push_back(start);
    const Mat4 clip = view.worldToClip();
    while (!frontier.empty())
    {
        const OctreeNode *node = frontier.back();
        frontier.pop_back();
        if (!node || !visited.insert(node).second)
            continue;
        if (node->occupied)
            visible.push_back(node);
        else{
            for (Axis axis : {Axis::X, Axis::Y, Axis::Z})
            {
                for (Direction dir : {Direction::Negative, Direction::Positive})
                {
                    std::vector<const OctreeNode *> neighbors;
                    node->getNeighbors(axis, dir, neighbors);
                    for (const OctreeNode *neighbor : neighbors)
                    {
                        if (neighbor && !visited.count(neighbor) && aabbIntersectsFrustum(neighbor->bounds, clip))
                            frontier.push_back(neighbor);
                    }
                }
            }
        }
    }
    return visible;
}

std::vector<const CompiledNode*> OctreeRasterizer::visibleCells(const CompiledOctree& tree, const ViewPoint& view) const {
    std::vector<const CompiledNode*> visible;
    if (tree.nodeCount() == 0) return visible;

    if (visitStamp_.size() != tree.nodeCount()) visitStamp_.assign(tree.nodeCount(), 0);
    ++traversalStamp_;
    if (traversalStamp_ == 0) {
        std::fill(visitStamp_.begin(), visitStamp_.end(), 0);
        traversalStamp_ = 1;
    }
    auto pos = view.cameraPosition();
    NodeId start = InvalidNode;
    const OctreeNode* sourceStart = nullptr;
    // CompiledOctree currently stores terminal cells, so locate once by source
    // pointer; all subsequent operations use integer IDs and flat ranges.
    // This linear lookup is outside the hot neighbor traversal loop.
    for (NodeId id = 0; id < tree.nodeCount(); ++id) {
        const CompiledNode& n = tree.node(id);
        // if (n.source && n.bounds.contains(pos)) { start = id; sourceStart = n.source; break; }
        if ( n.bounds.contains(pos)) { start = id; break; }
    }
    // (void)sourceStart;
    if (start == InvalidNode)
        return visible;

    frontier_.clear();
    frontier_.push_back(start);
    const Mat4 clip = view.worldToClip();
    while (!frontier_.empty())
    {
        const NodeId id = frontier_.back();
        frontier_.pop_back();
        if (id == InvalidNode || id >= tree.nodeCount() || visitStamp_[id] == traversalStamp_)
            continue;
        visitStamp_[id] = traversalStamp_;
        const CompiledNode &node = tree.node(id);
        if (node.occupied)
            visible.push_back(&node);
        else{
            for (std::size_t face = 0; face < 6; ++face)
            {
                const std::uint32_t begin = node.neighborBegin[face];
                const std::uint32_t end = begin + node.neighborCount[face];
                const auto &neighbors = tree.neighborStorage();
                for (std::uint32_t i = begin; i < end; ++i)
                {
                    // std::cout<<i<<" chek neighbor node" <<std::endl;
                    const NodeId neighbor = neighbors[i];
                    if (neighbor == InvalidNode || visitStamp_[neighbor] == traversalStamp_)
                        continue;
                    if (aabbIntersectsFrustum(tree.node(neighbor).bounds, clip))
                        frontier_.push_back(neighbor);
                }
            }
        }
    }
    return visible;
}
const Vec3 faceNormales[6] = {
    {0.0f, 0.0f, -1.0f}, // Front
    {0.0f, 0.0f, 1.0f},  // Back
    {0.0f, -1.0f, 0.0f}, // Bottom
    {0.0f, 1.0f, 0.0f},  // Top
    {-1.0f, 0.0f, 0.0f}, // Left
    {1.0f, 0.0f, 0.0f}   // Right
};

const unsigned cubeFacesIndices[6][6] = {
    {0,1,2, 1,3,2}, // Front Face  (Z min)
    {4,6,5, 5,6,7}, // Back Face   (Z max)
    {0,4,1, 1,4,5}, // Bottom Face (Y min)
    { 2,3,6, 3,7,6},// Top Face    (Y max)
    {0,2,4, 2,6,4}, // Left Face   (X min)
    {1,5,3, 3,5,7}  // Right Face  (X max)
};
void OctreeRasterizer::rasterizeNodes(const std::vector<const OctreeNode*>& nodes, const ViewPoint& view)
{
    moc_->SetNearClipPlane(0.1f);
    moc_->ClearBuffer();
    const Mat4 clip = view.worldToClip();
    std::array<ClipVertex, 8> vertices{};

    for (const OctreeNode* node : nodes) {

        if (!node || !node->occupied) continue;
        const auto points = corners(node->bounds);
        for (std::size_t i = 0; i < points.size(); ++i) {
            vertices[i] = transform(points[i], clip);
        }

        std::vector<uint> indices;
        Vec3 nodeCenter = (node->bounds.min + node->bounds.max) * 0.5f;
        Vec3 toCamera = view.cameraPosition() - nodeCenter;


        for (int f = 0; f <6; ++f) {
            float dot = faceNormales[f].x * toCamera.x +
                        faceNormales[f].y * toCamera.y +
                        faceNormales[f].z * toCamera.z;

            if (dot > 0.0f)
            {
                // moc_->RenderTriangles(
                //     reinterpret_cast<const float*>(vertices.data()),
                //     cubeFacesIndices[f],
                //     2, // On ne dessine que les 2 triangles de cette face visible
                //     nullptr,
                //     MaskedOcclusionCulling::BACKFACE_CW, // Plus besoin de culling, on l'a fait au-dessus
                //     MaskedOcclusionCulling::CLIP_PLANE_ALL
                // );
                indices.push_back(cubeFacesIndices[f][0]);
                indices.push_back(cubeFacesIndices[f][1]);
                indices.push_back(cubeFacesIndices[f][2]);
                indices.push_back(cubeFacesIndices[f][3]);
                indices.push_back(cubeFacesIndices[f][4]);
                indices.push_back(cubeFacesIndices[f][5]);
            }
        }
        moc_->RenderTriangles(
            reinterpret_cast<const float*>(vertices.data()),
            indices.data(),
            indices.size()/3, // On ne dessine que les 2 triangles de cette face visible
            nullptr,
            MaskedOcclusionCulling::BACKFACE_CCW, // Plus besoin de culling, on l'a fait au-dessus
            MaskedOcclusionCulling::CLIP_PLANE_ALL
            );
    }
    if(false)for (const OctreeNode* node : nodes) {
            if (!node || node->occupied) continue;
            float xmin, ymin, xmax, ymax, nearestW;
            if (!projectBounds(node->bounds, clip, xmin, ymin, xmax, ymax, nearestW)) continue;
            const auto state = moc_->TestRect(xmin, ymin, xmax, ymax, nearestW);
        }
}

bool OctreeRasterizer::testBox(std::array<ClipVertex, 8> &boxCorner)
{
    float xmin =  numeric_limits<float>::infinity();
    float ymin =  numeric_limits<float>::infinity();
    float xmax = -numeric_limits<float>::infinity();
    float ymax = -numeric_limits<float>::infinity();
    float zMax = -numeric_limits<float>::infinity(); // we want the largest z = 1/w (closest)
    bool anyFront = false;
    bool anyBehind = false;
    for (const ClipVertex &q : boxCorner) {
        // q is clip-space (proj * view * pos)
        if (q.w > 0.0f) {
            anyFront = true;
            float ndcX = q.x / q.w;
            float ndcY = q.y / q.w;
            xmin = min(xmin, ndcX);
            xmax = max(xmax, ndcX);
            ymin = min(ymin, ndcY);
            ymax = max(ymax, ndcY);
            zMax = max(zMax, 1.0f / q.w); // largest 1/w = closest
        } else {
            anyBehind = true;
        }
    }

    if (!anyFront) {
        // All behind — conservative: treat as not visible or handle as you need
        return false;
    }
    if (anyBehind && anyFront) {
        // straddles near plane — conservative option:
        return true; // don't occlude
        // Or do proper clipping against near plane to compute correct ndc/w
    }

    // pass wmin = 1.0f / zMax (clamp zMax)
    zMax = max(zMax, 1e-6f);
    float wmin = 1.0f / zMax;
    return moc_->TestRect(xmin, ymin, xmax, ymax, wmin) == MaskedOcclusionCulling::VISIBLE;
}

void OctreeRasterizer::rasterize(OcclusionOctree& tree, const ViewPoint& view) {
    return rasterizeNodes(visibleCells(tree, view), view);
}
void OctreeRasterizer::renderFrontToBack(const CompiledOctree& tree, const ViewPoint& view)  {
    moc_->ClearBuffer();
    if (tree.nodeCount()==0) return;
    const Mat4 clip = view.worldToClip();
    const Frustum frustum = extractFrustum(clip);
    moc_->SetNearClipPlane(0.0001);
    const Vec3 cameraPos = view.cameraPosition();
    // recusive visit from the root ( index 0)
    renderNodeRecursive(tree, 0, cameraPos, frustum, clip);
}


// Helper to iterate a single axis front-to-back from a clamped pivot cell
template <typename Func>
void traverseAxis(int camCell, int dim, Func&& callback) {
    // Pass 1: From camera cell outward to the positive boundary (dim - 1)
    for (int i = camCell; i < dim; ++i) {
        callback(i);
    }
    // Pass 2: From just behind the camera cell outward to the negative boundary (0)
    for (int i = camCell - 1; i >= 0; --i) {
        callback(i);
    }
}

bool posInCell(const CompiledGraphNode&c, const Vec3 &cameraPos){
    if(c.bounds.contains(cameraPos))
    {
        //check if position in the grid is invalid
        Vec3 boundsize=c.bounds.max-c.bounds.min;
        Vec3 cellsize;
        cellsize.x=(boundsize.x/float(c.gridDims[0]));
        cellsize.y=(boundsize.y/float(c.gridDims[1]));
        cellsize.z=(boundsize.z/float(c.gridDims[2]));
        //cellsize sould be around a cube

        Vec3 camoffset=cameraPos-c.bounds.min;
        uint camidx[3]; camidx[0]=std::round(camoffset.x/cellsize.x);
        camidx[1]=std::round(camoffset.y/cellsize.x);
        camidx[2]=std::round(camoffset.z/cellsize.x);
        if(camidx[0]<c.gridDims[0]&&camidx[1]<c.gridDims[1]&&camidx[2]<c.gridDims[2]) //contains can be to permissive on bounds.max
            if(c.octGrid[ camidx[0] + camidx[1]*c.gridDims[0] +camidx[2]* c.gridDims[0]*c.gridDims[1] ] !=InvalidNode )
            {
                return true;
            }
    }
    return false;
}
void OctreeRasterizer::renderFrontToBack(CompiledGraph& graph,const CompiledOctree& tree, const ViewPoint& view)  {

    std::vector<CompiledNode*> visitednodes;
    auto renderGridFrontToBack =[&](const CompiledGraphNode& grid, const Vec3& cameraPos,const CompiledOctree&tree,const Frustum &frustum,const Mat4&clip,float dist2cam) ->void {

        float minB[3]  = { grid.bounds.min.x, grid.bounds.min.y, grid.bounds.min.z };
        float maxB[3]  = { grid.bounds.max.x, grid.bounds.max.y, grid.bounds.max.z };
        float cam[3]   = { cameraPos.x, cameraPos.y, cameraPos.z };
        int   pivot[3] = { 0, 0, 0 };

        // 1. Convert camera world position into clamped grid cell indices
        for (int i = 0; i < 3; ++i) {
            float extent = maxB[i] - minB[i];
            float norm   = (extent > 0.0f) ? ((cam[i] - minB[i]) / extent) : 0.0f;
            int   cell   = static_cast<int>(std::floor(norm * static_cast<float>(grid.gridDims[i])));

            pivot[i] = std::clamp(cell, 0, static_cast<int>(grid.gridDims[i]) - 1);
        }

        // 2. Traverse Z, Y, and X outward from the camera's pivot cell
        const size_t dimX = grid.gridDims[0];
        const size_t dimY = grid.gridDims[1];
        const size_t dimZ = grid.gridDims[2];

        traverseAxis(pivot[2], static_cast<int>(dimZ), [&](int z) {
            const size_t zOffset = static_cast<size_t>(z) * dimY;

            traverseAxis(pivot[1], static_cast<int>(dimY), [&](int y) {
                const size_t yzOffset = (zOffset + static_cast<size_t>(y)) * dimX;

                traverseAxis(pivot[0], static_cast<int>(dimX), [&](int x) {
                    NodeId nodeid = grid.octGrid[yzOffset + static_cast<size_t>(x)];
                    if(nodeid!=InvalidNode){
                        auto node=tree.node(nodeid);
                        if(!node.visited){
                            node.visited=true;
                            visitednodes.push_back(&node);
                            //if (!node.boundpointsind.empty())
                            {
                                //if (aabbIntersectsFrustum(node.bounds, frustum))
                                {

                                    //test oct bounds against drawn portals
                                    float xMin = node.bounds.min.x, xMax = node.bounds.max.x;//+theta*extents.x;
                                    float yMin = node.bounds.min.y, yMax = node.bounds.max.y;//+theta*extents.x;
                                    float zMin = node.bounds.min.z, zMax = node.bounds.max.z;//+theta*extents.x;

                                    ClipVertex q0 = transform(Vec3(xMin, yMin, zMin) , clip);
                                    ClipVertex q1 = transform(Vec3(xMax, yMin, zMin) , clip);
                                    ClipVertex q2 = transform(Vec3(xMin, yMax, zMin) , clip);
                                    ClipVertex q3 = transform(Vec3(xMax, yMax, zMin) , clip);
                                    ClipVertex q4 = transform(Vec3(xMin, yMin, zMax) , clip);
                                    ClipVertex q5 = transform(Vec3(xMax, yMin, zMax) , clip);
                                    ClipVertex q6 = transform(Vec3(xMin, yMax, zMax) , clip);
                                    ClipVertex q7 = transform(Vec3(xMax, yMax, zMax) , clip);

                                    float iw0 = 1.0f / q0.w; float iw1 = 1.0f / q1.w; float iw2 = 1.0f / q2.w; float iw3 = 1.0f / q3.w;
                                    float iw4 = 1.0f / q4.w; float iw5 = 1.0f / q5.w; float iw6 = 1.0f / q6.w; float iw7 = 1.0f / q7.w;

                                    // extremas NDC
                                    float xmin = std::min({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
                                    float xmax = std::max({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
                                    float ymin = std::min({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
                                    float ymax = std::max({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
                                    float faresttW =std::max({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
                                    float nearestW =std::min({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});

                                    if( (dist2cam<0.0f) ||(faresttW>0.0001f&& moc_->TestRectAgainstPortalBuffer(xmin, ymin, xmax, ymax)))// == MaskedOcclusionCulling::VISIBLE)
                                renderNodeRecursive(tree, nodeid, cameraPos, frustum, clip);
                                        if(false){
                                        auto distv= (cameraPos-node.bounds.center());
                                        auto dist = std::sqrt(distv.x*distv.x+distv.y*distv.y+distv.z*distv.z)
                                                    - (node.bounds.max.x-node.bounds.min.x)*0.5f;

                                        MaskedOcclusionCulling::VertexLayout SoAVertexLayout(12, 4, 8);// (sizeof(float), 3 * sizeof(float), 6 * sizeof(float));
                                        unsigned int lodselected= 0;(0.07f*dist);
                                        lodselected=std::min(2*lodselected, (unsigned int)node.boundlodcount.size()-2);
                                        auto starti=node.boundlodcount[lodselected];
                                        auto endi=node.boundlodcount[lodselected+1];


                                        // std::vector<float> daverts;
                                        // for(auto &v:node.boundpointsvert){
                                        //     daverts.push_back(v.x);
                                        //     daverts.push_back(v.y);
                                        //     daverts.push_back(v.z);
                                        //     daverts.push_back(v.z);
                                        // }

                                        if(starti!=endi)
                                            moc_->RenderTriangles(
                                                reinterpret_cast<const float *>(node.boundpointsvert.data()),
                                                &node.boundpointsind[starti], //node.boundpointsind
                                                (endi-starti)/3, //node.boundpointsind.size() / 3,
                                                clip.m,
                                                MaskedOcclusionCulling:: BACKFACE_CCW,
                                                MaskedOcclusionCulling::CLIP_PLANE_NONE
                                                ,SoAVertexLayout);
                                    }
                                }
                            }
                        }
                    }
                });
            });
        });
    };

    const Mat4 clip = view.worldToClip();
    const Frustum frustum = extractFrustum(clip);
    moc_->ClearBuffer();
    moc_->SetNearClipPlane(0.0001);

    //init portalmask to 1
    uint portalmasksize = moc_->GetPortalMaskBufferWordCount();
    uint * portalmask=new uint[portalmasksize];
    memset(portalmask,0xFFFFFFFF,sizeof(uint)*portalmasksize);


    const Vec3 cameraPos = view.cameraPosition();
    if(!graph.currentcell)
    {
        //find cellwith camerapos
        for(auto &c:graph.cells())
        {
            if(posInCell(c,cameraPos)){
                graph.currentcell=&c;
                break;
            }
            auto dist=(cameraPos - c.bounds.center());
            auto d2=std::sqrt(dist.x*dist.x+dist.y*dist.y+dist.z*dist.z);
            std::cout<<d2<<std::endl;
            if(d2<9)//DEBUG
                graph.currentcell=&c;
        }
    }
    //TODO detect portal proximity because of cell overlapping
    else if(!posInCell(*graph.currentcell,cameraPos))//graph.currentcell->bounds.contains(cameraPos)){
    {
        //currentcell changed: seek portals
        CompiledGraphNode *newcurrent{nullptr};
        for(auto &p:graph.currentcell->portalpointers)
        {
            auto &portal=graph.portal(p);
            for(auto& l:portal.link){
                auto &celll=graph.cell(l);
                //    if(&celll!=graph.currentcell)
                if(posInCell(celll,cameraPos))
                //if(celll.bounds.contains(cameraPos))
                {
                    newcurrent=&celll;
                    break;
                }
            }
            if(newcurrent)
                break;
        }
        if(!newcurrent)
        {
            std::cerr<<"no portal to current cell found"<<std::endl;
            //find cellwith camerapos
            int cellid=0;
            for(auto &c:graph.cells())
            {
                if(posInCell(c,cameraPos))
                //if(c.bounds.contains(cameraPos))
                {
                    newcurrent=&c;
                    break;
                }
                cellid++;
            }
        }
        if(newcurrent)graph.currentcell=newcurrent;
    }

    struct BFSTask {
        CompiledGraphNode* cell;
        //unsigned int* inherited_mask;
        float distance_to_camera;
        bool operator>(const BFSTask& other) const {
            return distance_to_camera > other.distance_to_camera;
        }
    };
    if(!graph.currentcell->bounds.contains(cameraPos))
        std::cerr<<"no  current cell found"<<std::endl;

    // Déclaration de la file d'attente prioritaire
    std::priority_queue<BFSTask, std::vector<BFSTask>, std::greater<BFSTask>> bfs_queue;

    //std::vector<std::pair<CompiledGraphNode*,float>> candidatecells;
   std::priority_queue<BFSTask, std::vector<BFSTask>, std::greater<BFSTask>> candidatecells;



    auto drawportals=[&](CompiledGraphNode&currentcell, unsigned int* cur_inherited_mask,float dist )->void{
        //candidatecells.clear();

        bool dynamic_portal_opened = false;
        moc_->ClearPortalBuffer();
        for(auto &p:currentcell.portalpointers)
        {
            auto portal = graph.portal(p);

            if (!aabbIntersectsFrustum(portal.bounds, frustum)) {
                continue;
            }
            float xMin = portal.bounds.min.x, xMax = portal.bounds.max.x;//+theta*extents.x;
            float yMin = portal.bounds.min.y, yMax = portal.bounds.max.y;//+theta*extents.x;
            float zMin = portal.bounds.min.z, zMax = portal.bounds.max.z;//+theta*extents.x;

            ClipVertex q0 = transform(Vec3(xMin, yMin, zMin) , clip);
            ClipVertex q1 = transform(Vec3(xMax, yMin, zMin) , clip);
            ClipVertex q2 = transform(Vec3(xMin, yMax, zMin) , clip);
            ClipVertex q3 = transform(Vec3(xMax, yMax, zMin) , clip);
            ClipVertex q4 = transform(Vec3(xMin, yMin, zMax) , clip);
            ClipVertex q5 = transform(Vec3(xMax, yMin, zMax) , clip);
            ClipVertex q6 = transform(Vec3(xMin, yMax, zMax) , clip);
            ClipVertex q7 = transform(Vec3(xMax, yMax, zMax) , clip);
            float iw0 = 1.0f / q0.w; float iw1 = 1.0f / q1.w; float iw2 = 1.0f / q2.w; float iw3 = 1.0f / q3.w;
            float iw4 = 1.0f / q4.w; float iw5 = 1.0f / q5.w; float iw6 = 1.0f / q6.w; float iw7 = 1.0f / q7.w;

            // NDC extremas
            float xmin = std::min({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
            float xmax = std::max({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
            float ymin = std::min({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
            float ymax = std::max({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
            float faresttW =std::max({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
            float nearestW =std::min({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});

            //TODO detect portal traversal


             if(!( nearestW<0.0001f|| moc_->TestRect(xmin, ymin, xmax, ymax, std::max(0.0001f, nearestW)) == MaskedOcclusionCulling::VISIBLE))
                 continue;

            CompiledGraphNode*nextcell=nullptr;
            for(auto&l:portal.link)
            {
                nextcell = &graph.cell(l);
                if(&graph.cell(l) != &currentcell) break;
            }
            if(nextcell->visited) continue;
            //candidatecells.emplace_back(std::pair<CompiledGraphNode*,float>{nextcell,nearestW+10});//add offseto avoid negative value;
            candidatecells.push({nextcell,nearestW+10000});//nearestW+(faresttW-nearestW)*0.5f+100.0f});
            dynamic_portal_opened = true;
            if (!portal.boundpointsind.empty()&&dist>=0.0f) {
                // auto distv= (cameraPos-portal.bounds.center());

                moc_->RenderTrianglesToPortalBuffer(reinterpret_cast<const float *>(portal.boundpointsvert.data()),
                                                    portal.boundpointsind.data(),
                                                    portal.boundpointsind.size() / 3,
                                                    clip.m,
                                                    MaskedOcclusionCulling::BACKFACE_NONE, //CCW,
                                                    MaskedOcclusionCulling::CLIP_PLANE_NONE,//CLIP_PLANE_ALL problem in patched MOC?
                                                    nullptr, //   cur_inherited_mask,
                                                    MaskedOcclusionCulling::VertexLayout(12, 4, 8));

            }
        }
        if (!dynamic_portal_opened)
            return;

        //std::cout<<"adding "<<candidatecells.size()<<" in frustum cells on "<<currentcell.portalpointers.size()<<std::endl;
        while(!candidatecells.empty()){BFSTask t=candidatecells.top();candidatecells.pop();
        //for(auto &next_cell:candidatecells){
            renderGridFrontToBack(*t.cell,cameraPos,tree,frustum,clip, t.distance_to_camera);

           /* unsigned int* next_branch_mask = new unsigned int[portalmasksize];
            memcpy(next_branch_mask, moc_->GetPortalMaskBuffer(), portalmasksize * sizeof(unsigned int));*/
            //bfs_queue.push({next_cell.first,/* next_branch_mask,*/ next_cell.second});
            bfs_queue.push({t.cell,/* next_branch_mask,*/ t.distance_to_camera});
        }


    };

    std::vector< CompiledGraphNode*> neighbors;
    std::vector<CompiledGraphNode*> visitedcells;

    renderGridFrontToBack(*graph.currentcell,cameraPos,tree,frustum,clip,0);

    drawportals(*graph.currentcell,portalmask,0);
    delete [] portalmask;

    visitedcells.push_back(graph.currentcell);
    bool recurs=true;
    if(recurs)   while(!bfs_queue.empty())
        {
            auto current=bfs_queue.top();
            auto &currentcell=*current.cell;
            auto &currentdist=current.distance_to_camera;
            //unsigned int* cur_inherited_mask = current.inherited_mask;

            //DEBUG
            //   if(currentdist>1)break;

            bfs_queue.pop();
            if (currentcell.visited) {
                //delete[] cur_inherited_mask;
                continue;
            }

            currentcell.visited = true;
            visitedcells.push_back(&currentcell);

            drawportals(currentcell,nullptr,currentdist);

            //delete [] cur_inherited_mask;
        }



    //cleaning
    std::cout<<visitedcells.size()<<" cells visited"<<std::endl;
    for(auto&v:visitedcells)v->visited=false;
    for(auto&v:visitednodes)v->visited=false;


}
std::array<ClipVertex, 8> vertices{};
std::array<uint, 36> indices{};
void OctreeRasterizer::rasterize(const CompiledOctree& tree, const ViewPoint& view) {
    // return rasterizeNodes(visibleCells(tree, view), view);
    // std::vector<const CompiledNode*> visible;
    uint nbvisibles{0};
    // if (tree.nodeCount() == 0) return visible;

    moc_->ClearBuffer();
    moc_->SetNearClipPlane(0.0001);
    if (visitStamp_.size() != tree.nodeCount()) visitStamp_.assign(tree.nodeCount(), 0);
    ++traversalStamp_;
    if (traversalStamp_ == 0) {
        std::fill(visitStamp_.begin(), visitStamp_.end(), 0);
        traversalStamp_ = 1;
    }
    auto pos = view.cameraPosition();
    NodeId start = InvalidNode;
    const OctreeNode* sourceStart = nullptr;
    // CompiledOctree currently stores terminal cells, so locate once by source
    // pointer; all subsequent operations use integer IDs and flat ranges.
    // This linear lookup is outside the hot neighbor traversal loop.
/*    for (NodeId id = 0; id < tree.nodeCount(); ++id) {
        const CompiledNode& n = tree.node(id);
        // if (n.source && n.bounds.contains(pos)) { start = id; sourceStart = n.source; break; }
        if ( n.bounds.contains(pos)) { start = id; break; }
    }*/
    start=tree.locate(pos);
    // (void)sourceStart;
    // if (start == InvalidNode)       return visible;

    frontier_.clear();
    visitStamp_[start] = traversalStamp_;
    //frontier_.push_back(start);
    const CompiledNode &node = tree.node(start);
    const Mat4 clip = view.worldToClip();
    auto frustum=extractFrustum(clip);
    for (std::size_t face = 0; face < 6; ++face)
    {
        const std::uint32_t begin = node.neighborBegin[face];
        const std::uint32_t end = begin + node.neighborCount[face];
        const auto &neighbors = tree.neighborStorage();
        for (std::uint32_t i = begin; i < end; ++i)
        {
            const NodeId neighbor = neighbors[i];
            if (neighbor == InvalidNode || visitStamp_[neighbor] == traversalStamp_)
                continue;
            if (aabbIntersectsFrustum(tree.node(neighbor).bounds, frustum))
                frontier_.push_back(neighbor);

        }
    }
    while (!frontier_.empty())
    {
        const NodeId id = frontier_.back();
        frontier_.pop_back();
        if (id == InvalidNode || id >= tree.nodeCount() || visitStamp_[id] == traversalStamp_)
            continue;
        visitStamp_[id] = traversalStamp_;
        const CompiledNode &node = tree.node(id);
        if (node.occupied)
        {

            nbvisibles++;
            const auto points = corners(node.bounds);
            for (std::size_t i = 0; i < points.size(); ++i)
            {
                vertices[i] = transform(points[i], clip);
            }

           // std::array<uint, 36> indices{};
            uint curidx = 0;
            Vec3 nodeCenter = (node.bounds.min + node.bounds.max) * 0.5f;
            Vec3 toCamera = pos - nodeCenter;

            for (int f = 0; f < 6; ++f)
            {
                float dot = faceNormales[f].x * toCamera.x +
                            faceNormales[f].y * toCamera.y +
                            faceNormales[f].z * toCamera.z;

                if (dot > 0.0f)
                {
                    memcpy(&indices[curidx], cubeFacesIndices[f], sizeof(uint) * 6 );
                    curidx += 6;
                }
            }
            moc_->RenderTriangles(
                reinterpret_cast<const float *>(vertices.data()),
                indices.data(),
                curidx / 3,
                nullptr,
                MaskedOcclusionCulling::BACKFACE_NONE,
                MaskedOcclusionCulling::CLIP_PLANE_NONE);
        }
        else{
            float xMin = node.bounds.min.x, xMax = node.bounds.max.x;//+theta*extents.x;
            float yMin = node.bounds.min.y, yMax = node.bounds.max.y;//+theta*extents.x;
            float zMin = node.bounds.min.z, zMax = node.bounds.max.z;//+theta*extents.x;

            ClipVertex q0 = transform(openu::Vec3(xMin, yMin, zMin) , clip);
            ClipVertex q1 = transform(Vec3(xMax, yMin, zMin) , clip);
            ClipVertex q2 = transform(Vec3(xMin, yMax, zMin) , clip);
            ClipVertex q3 = transform(Vec3(xMax, yMax, zMin) , clip);
            ClipVertex q4 = transform(Vec3(xMin, yMin, zMax) , clip);
            ClipVertex q5 = transform(Vec3(xMax, yMin, zMax) , clip);
            ClipVertex q6 = transform(Vec3(xMin, yMax, zMax) , clip);
            ClipVertex q7 = transform(Vec3(xMax, yMax, zMax) , clip);

                float iw0 = 1.0f / q0.w; float iw1 = 1.0f / q1.w; float iw2 = 1.0f / q2.w; float iw3 = 1.0f / q3.w;
                float iw4 = 1.0f / q4.w; float iw5 = 1.0f / q5.w; float iw6 = 1.0f / q6.w; float iw7 = 1.0f / q7.w;

                float xmin = std::min({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
                float xmax = std::max({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
                float ymin = std::min({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
                float ymax = std::max({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
                float faresttW =std::max({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
                float nearestW =std::min({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});

                if( nearestW<0.0001f|| moc_->TestRect(xmin, ymin, xmax, ymax, std::max(0.0001f, nearestW)) == MaskedOcclusionCulling::VISIBLE)

                for (std::size_t face = 0; face < 6; ++face)
                {
                    const std::uint32_t begin = node.neighborBegin[face];
                    const std::uint32_t end = begin + node.neighborCount[face];
                    const auto &neighbors = tree.neighborStorage();
                    for (std::uint32_t i = begin; i < end; ++i)
                    {
                        // std::cout<<i<<" chek neighbor node" <<std::endl;
                        const NodeId neighbor = neighbors[i];
                        if (neighbor == InvalidNode || visitStamp_[neighbor] == traversalStamp_)
                            continue;
                        if (aabbIntersectsFrustum(tree.node(neighbor).bounds, frustum))
                            //   {
                            //     float xmin, ymin, xmax, ymax, nearestW;
                            //     xmin = ymin = std::numeric_limits<float>::infinity();
                            //     xmax = ymax = -std::numeric_limits<float>::infinity();
                            //     nearestW = std::numeric_limits<float>::infinity();
                            //     bool front = false, behind = false;
                            //     for (const ClipVertex& q : boxCorner) {
                            //         if (q.w > 0.0f) {
                            //             front = true;
                            //             xmin = std::min(xmin, q.x / q.w); xmax = std::max(xmax, q.x / q.w);
                            //             ymin = std::min(ymin, q.y / q.w); ymax = std::max(ymax, q.y / q.w);
                            //             nearestW = std::min(nearestW, q.w);
                            //         } else behind = true;
                            //     }
                            //     if (!front) return false;
                            //     if (behind) { xmin = -1.0f; ymin = -1.0f; xmax = 1.0f; ymax = 1.0f; nearestW = 0.0001f; }
                            //     //return true;

                            //     return moc_->TestRect(xmin, ymin, xmax, ymax, nearestW) == MaskedOcclusionCulling::VISIBLE;
                            //   }
                            frontier_.push_back(neighbor);

                    }
                }
        }
    }

    std::cout<<nbvisibles<<std::endl;
}

void OctreeRasterizer::renderNodeRecursive(const CompiledOctree& tree, NodeId id, const Vec3& cameraPos, const Frustum& frustum, const Mat4& clip) {
    //if (id == InvalidNode) return;

    const CompiledNode& node =tree.node(id);

    if (!aabbIntersectsFrustum(node.bounds, frustum)) {
        return;
    }
    if (!node.boundpointsind.empty()) {
        auto distv= (cameraPos-node.bounds.center());
        auto dist = std::sqrt(distv.x*distv.x+distv.y*distv.y+distv.z*distv.z)
                    - (node.bounds.max.x-node.bounds.min.x)*0.5f;

        MaskedOcclusionCulling::VertexLayout SoAVertexLayout(12, 4, 8);// (sizeof(float), 3 * sizeof(float), 6 * sizeof(float));
        unsigned int lodselected=0;  (0.1f*dist);
        lodselected=std::min(2*lodselected, (unsigned int)node.boundlodcount.size()-2);
        auto starti=node.boundlodcount[lodselected];
        auto endi=node.boundlodcount[lodselected+1];
        if(starti!=endi)
            moc_->RenderTriangles(
                reinterpret_cast<const float *>(node.boundpointsvert.data()),
                &node.boundpointsind[starti], //node.boundpointsind
                (endi-starti)/3, //node.boundpointsind.size() / 3,
                clip.m,
                MaskedOcclusionCulling:: BACKFACE_CCW,
                MaskedOcclusionCulling::CLIP_PLANE_ALL,
                SoAVertexLayout);

        return;
    }
    if (node.children[0] == InvalidNode) {
        if(node.occupied) {

            const auto points = corners(node.bounds);
            for (std::size_t i = 0; i < points.size(); ++i)
            {
                vertices[i] = transform(points[i], clip);
            }

            uint curidx = 0;
            Vec3 nodeCenter = (node.bounds.min + node.bounds.max) * 0.5f;
            Vec3 toCamera = cameraPos - nodeCenter;

            for (int f = 0; f < 6; ++f)
            {
                float dot = faceNormales[f].x * toCamera.x +
                            faceNormales[f].y * toCamera.y +
                            faceNormales[f].z * toCamera.z;

                if (dot > 0.0f)
                {
                    memcpy(&indices[curidx], cubeFacesIndices[f], sizeof(uint) * 6 );
                    curidx += 6;
                }
            }
            moc_->RenderTriangles(
                reinterpret_cast<const float *>(vertices.data()),
                indices.data(),
                curidx / 3,
                nullptr,
                MaskedOcclusionCulling::BACKFACE_NONE,
                MaskedOcclusionCulling::CLIP_PLANE_NONE);
        }
        return;
    }

    float xMin = node.bounds.min.x, xMax = node.bounds.max.x;
    float yMin = node.bounds.min.y, yMax = node.bounds.max.y;
    float zMin = node.bounds.min.z, zMax = node.bounds.max.z;
    ClipVertex q0 = transform(openu::Vec3(xMin, yMin, zMin) , clip);
    ClipVertex q1 = transform(Vec3(xMax, yMin, zMin) , clip);
    ClipVertex q2 = transform(Vec3(xMin, yMax, zMin) , clip);
    ClipVertex q3 = transform(Vec3(xMax, yMax, zMin) , clip);
    ClipVertex q4 = transform(Vec3(xMin, yMin, zMax) , clip);
    ClipVertex q5 = transform(Vec3(xMax, yMin, zMax) , clip);
    ClipVertex q6 = transform(Vec3(xMin, yMax, zMax) , clip);
    ClipVertex q7 = transform(Vec3(xMax, yMax, zMax) , clip);
    float iw0 = 1.0f / q0.w; float iw1 = 1.0f / q1.w; float iw2 = 1.0f / q2.w; float iw3 = 1.0f / q3.w;
    float iw4 = 1.0f / q4.w; float iw5 = 1.0f / q5.w; float iw6 = 1.0f / q6.w; float iw7 = 1.0f / q7.w;
    float xmin = std::min({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
    float xmax = std::max({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
    float ymin = std::min({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
    float ymax = std::max({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
    float faresttW =std::max({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
    float nearestW =std::min({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});

    if( nearestW<0.0001f|| moc_->TestRect(xmin, ymin, xmax, ymax, std::max(0.001f, nearestW)) == MaskedOcclusionCulling::VISIBLE)
    {
        Vec3 center = node.bounds.center();

        std::uint8_t closestChildIndex = 0;
        if (cameraPos.x >= center.x) closestChildIndex |= 1u;
        if (cameraPos.y >= center.y) closestChildIndex |= 2u;
        if (cameraPos.z >= center.z) closestChildIndex |= 4u;

        // XOR (^) to draw front to back
        for (std::uint8_t i = 0; i < 8; ++i) {
            std::uint8_t childOrder = i ^ closestChildIndex;
            NodeId childId = node.children[childOrder];

            if (childId != InvalidNode) {
                renderNodeRecursive(tree, childId, cameraPos, frustum, clip);
            }
        }
    }
}
} // namespace openu
