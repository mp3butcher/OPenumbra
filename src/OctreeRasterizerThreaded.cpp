#include "openu/OctreeRasterizer.hpp"

#include "CullingThreadpool.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <queue>
#include <vector>

namespace openu {
namespace {

std::array<Vec3, 8> threadedCorners(const AABB& b) {
    return {{{b.min.x, b.min.y, b.min.z}, {b.max.x, b.min.y, b.min.z},
             {b.min.x, b.max.y, b.min.z}, {b.max.x, b.max.y, b.min.z},
             {b.min.x, b.min.y, b.max.z}, {b.max.x, b.min.y, b.max.z},
             {b.min.x, b.max.y, b.max.z}, {b.max.x, b.max.y, b.max.z}}};
}

ClipVertex threadedTransform(const Vec3& p, const Mat4& m) {
    return {m.m[0] * p.x + m.m[4] * p.y + m.m[8] * p.z + m.m[12],
            m.m[1] * p.x + m.m[5] * p.y + m.m[9] * p.z + m.m[13],
            m.m[2] * p.x + m.m[6] * p.y + m.m[10] * p.z + m.m[14],
            m.m[3] * p.x + m.m[7] * p.y + m.m[11] * p.z + m.m[15]};
}

Frustum threadedFrustum(const Mat4& clip) {
    Frustum f;
    const float signs[6][2] = {{1, 1}, {1, -1}, {1, 1}, {1, -1}, {1, 1}, {1, -1}};
    const int axis[6] = {0, 0, 1, 1, 2, 2};
    for (int i = 0; i < 6; ++i) {
        const int a = axis[i];
        const float s = signs[i][1];
        f.planes[i].normal = Vec3(clip.m[3] + s * clip.m[a],
                                  clip.m[7] + s * clip.m[4 + a],
                                  clip.m[11] + s * clip.m[8 + a]);
        f.planes[i].d = clip.m[15] + s * clip.m[12 + a];
        const float len = std::sqrt(f.planes[i].normal.x * f.planes[i].normal.x +
                                    f.planes[i].normal.y * f.planes[i].normal.y +
                                    f.planes[i].normal.z * f.planes[i].normal.z);
        if (len > 0.0f) {
            f.planes[i].normal = f.planes[i].normal / len;
            f.planes[i].d /= len;
        }
    }
    return f;
}

bool threadedIntersects(const AABB& box, const Frustum& f) {
    const Vec3 center = box.center();
    const Vec3 ext = (box.max - box.min) * 0.5f;
    for (const auto& p : f.planes) {
        const float radius = ext.x * std::abs(p.normal.x) + ext.y * std::abs(p.normal.y) + ext.z * std::abs(p.normal.z);
        if (p.distance(center) < -radius) return false;
    }
    return true;
}

constexpr unsigned int threadedBoxIndices[] = {
    0,1,2, 1,3,2, 4,6,5, 5,6,7, 0,4,1, 1,4,5,
    2,3,6, 3,7,6, 0,2,4, 2,6,4, 1,5,3, 3,5,7
};

void queueNode(CullingThreadpool& pool, const CompiledOctree& tree, NodeId id,
               const Vec3& camera, const Frustum& frustum, const Mat4& clip) {
    if (id == InvalidNode || id >= tree.nodeCount()) return;
    const CompiledNode& node = tree.node(id);
    if (!threadedIntersects(node.bounds, frustum)) return;

    // Threadpool rendering is asynchronous. Flush before each query so the
    // front-to-back traversal sees all occluders queued from nearer nodes.
    if (node.children[0] == InvalidNode && node.boundpointsind.empty() && !node.occupied) return;

    if (!node.boundpointsind.empty()) {
        const Vec3 delta = camera - node.bounds.center();
        const float dist = std::sqrt(delta.x * delta.x + delta.y * delta.y + delta.z * delta.z) -
                           (node.bounds.max.x - node.bounds.min.x) * 0.5f;
        unsigned int lod = 0;
        if (node.boundlodcount.size() >= 2) {
            lod = std::min(2 * lod, static_cast<unsigned int>(node.boundlodcount.size() - 2));
            const unsigned int begin = node.boundlodcount[lod];
            const unsigned int end = node.boundlodcount[lod + 1];
            if (begin != end) {
                pool.SetMatrix(clip.m);
                pool.SetVertexLayout(MaskedOcclusionCulling::VertexLayout(12, 4, 8));
                pool.RenderTriangles(reinterpret_cast<const float*>(node.boundpointsvert.data()),
                                     node.boundpointsind.data() + begin,
                                     static_cast<int>((end - begin) / 3),
                                     MaskedOcclusionCulling::BACKFACE_CCW,
                                     MaskedOcclusionCulling::CLIP_PLANE_ALL);
            }
        }
        (void)dist;
        return;
    }

    if (node.children[0] == InvalidNode) {
        if (!node.occupied) return;
        const auto points = threadedCorners(node.bounds);
        std::array<ClipVertex, 8> vertices{};
        for (std::size_t i = 0; i < points.size(); ++i) vertices[i] = threadedTransform(points[i], clip);
        pool.RenderTriangles(reinterpret_cast<const float*>(vertices.data()), threadedBoxIndices, 12,
                             MaskedOcclusionCulling::BACKFACE_NONE,
                             MaskedOcclusionCulling::CLIP_PLANE_NONE);
        return;
    }

    const auto points = threadedCorners(node.bounds);
    std::array<ClipVertex, 8> vertices{};
    float xmin = std::numeric_limits<float>::infinity();
    float ymin = xmin;
    float xmax = -xmin;
    float ymax = -xmin;
    float nearestW = xmin;
    bool anyFront = false;
    bool anyBehind = false;
    for (std::size_t i = 0; i < points.size(); ++i) {
        vertices[i] = threadedTransform(points[i], clip);
        const auto& q = vertices[i];
        if (q.w > 0.0001f) {
            anyFront = true;
            xmin = std::min(xmin, q.x / q.w); xmax = std::max(xmax, q.x / q.w);
            ymin = std::min(ymin, q.y / q.w); ymax = std::max(ymax, q.y / q.w);
            nearestW = std::min(nearestW, q.w);
        } else anyBehind = true;
    }
    bool visible = anyBehind || !anyFront;
    if (anyFront) {
        pool.Flush();
        visible = visible || pool.TestRect(xmin, ymin, xmax, ymax, std::max(0.001f, nearestW)) == MaskedOcclusionCulling::VISIBLE;
    }
    if (!visible) return;

    std::uint8_t nearChild = 0;
    const Vec3 center = node.bounds.center();
    if (camera.x >= center.x) nearChild |= 1;
    if (camera.y >= center.y) nearChild |= 2;
    if (camera.z >= center.z) nearChild |= 4;
    for (std::uint8_t i = 0; i < 8; ++i) {
        const NodeId child = node.children[i ^ nearChild];
        if (child != InvalidNode) queueNode(pool, tree, child, camera, frustum, clip);
    }
}

} // namespace

void OctreeRasterizer::renderFrontToBack(CullingThreadpool& pool,
                                         const CompiledOctree& tree,
                                         const ViewPoint& view) {
    pool.ClearBuffer();
    pool.SetNearClipPlane(0.0001f);
    if (tree.nodeCount() == 0) return;
    const Mat4 clip = view.worldToClip();
    const Frustum frustum = threadedFrustum(clip);
    queueNode(pool, tree, 0, view.cameraPosition(), frustum, clip);
    pool.Flush();
}

void OctreeRasterizer::renderFrontToBack(CullingThreadpool& pool, CompiledGraph& graph,
                                         const CompiledOctree& tree, const ViewPoint& view) {
    pool.ClearBuffer();
    pool.SetNearClipPlane(0.0001f);
    if (tree.nodeCount() == 0 || graph.cellCount() == 0) return;

    const Mat4 clip = view.worldToClip();
    const Frustum frustum = threadedFrustum(clip);
    const Vec3 camera = view.cameraPosition();
    GraphNodeId start = graph.currentcellid;
    if (start == InvalidGraphNode || start >= graph.cellCount() ||
        !graph.cell(start).bounds.contains(camera)) {
        start = InvalidGraphNode;
        for (GraphNodeId i = 0; i < graph.cellCount(); ++i) {
            if (graph.cell(i).bounds.contains(camera)) { start = i; break; }
        }
    }
    if (start == InvalidGraphNode) {
        pool.Flush();
        return;
    }
    graph.currentcellid = start;

    // Traverse only graph cells connected through frustum-visible portals. This
    // keeps the graph/PVS restriction while the worker pool handles triangle rasterization.
    std::vector<std::uint8_t> visited(graph.cellCount(), 0);
    std::queue<GraphNodeId> pending;
    pending.push(start);
    while (!pending.empty()) {
        const GraphNodeId cellId = pending.front();
        pending.pop();
        if (cellId >= graph.cellCount() || visited[cellId]) continue;
        visited[cellId] = 1;
        const CompiledGraphNode& cell = graph.cell(cellId);

        const std::size_t dx = cell.gridDims[0], dy = cell.gridDims[1], dz = cell.gridDims[2];
        if (dx == 0 || dy == 0 || dz == 0) continue;
        int pivot[3]{};
        const float minBounds[3] = {cell.bounds.min.x, cell.bounds.min.y, cell.bounds.min.z};
        const float maxBounds[3] = {cell.bounds.max.x, cell.bounds.max.y, cell.bounds.max.z};
        const float cam[3] = {camera.x, camera.y, camera.z};
        const std::size_t dims[3] = {dx, dy, dz};
        for (int axis = 0; axis < 3; ++axis) {
            const float extent = maxBounds[axis] - minBounds[axis];
            const float norm = extent > 0.0f ? (cam[axis] - minBounds[axis]) / extent : 0.0f;
            pivot[axis] = std::clamp(static_cast<int>(std::floor(norm * dims[axis])), 0,
                                     static_cast<int>(dims[axis]) - 1);
        }
        auto axisOrder = [](int pivotIndex, int dim) {
            std::vector<int> order;
            order.reserve(dim);
            for (int i = pivotIndex; i < dim; ++i) order.push_back(i);
            for (int i = pivotIndex - 1; i >= 0; --i) order.push_back(i);
            return order;
        };
        const auto xs = axisOrder(pivot[0], static_cast<int>(dx));
        const auto ys = axisOrder(pivot[1], static_cast<int>(dy));
        const auto zs = axisOrder(pivot[2], static_cast<int>(dz));
        for (int z : zs) for (int y : ys) for (int x : xs) {
            const std::size_t index = static_cast<std::size_t>(x) + static_cast<std::size_t>(y) * dx +
                                      static_cast<std::size_t>(z) * dx * dy;
            if (index >= cell.octGrid.size()) continue;
            const NodeId node = cell.octGrid[index];
            if (node != InvalidNode) queueNode(pool, tree, node, camera, frustum, clip);
        }

        for (PortalId portalId : cell.portalpointers) {
            if (portalId >= graph.portalCount()) continue;
            const CompiledPortal& portal = graph.portal(portalId);
            if (!threadedIntersects(portal.bounds, frustum)) continue;
            for (GraphNodeId linked : portal.link) {
                if (linked < graph.cellCount() && linked != cellId && !visited[linked]) pending.push(linked);
            }
        }
    }
    pool.Flush();
}

} // namespace openu
