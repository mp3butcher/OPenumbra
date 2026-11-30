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

    // Extraction basée sur les lignes de la matrice (indices : [ligne][colonne])
    // Gauche
    frustum.planes[0].normal = Vec3(clip.m[3 +4* 0] + clip.m[0 +4* 0], clip.m[3 +4* 1] + clip.m[0 +4* 1], clip.m[3 +4* 2] + clip.m[0 +4* 2]);
    frustum.planes[0].d      = clip.m[3 +4* 3] + clip.m[0 +4* 3];
    // Droite
    frustum.planes[1].normal = Vec3(clip.m[3 +4* 0] - clip.m[0 +4* 0], clip.m[3 +4* 1] - clip.m[0 +4* 1], clip.m[3 +4* 2] - clip.m[0 +4* 2]);
    frustum.planes[1].d      = clip.m[3 +4* 3] - clip.m[0 +4* 3];
    // Bas
    frustum.planes[2].normal = Vec3(clip.m[3 +4* 0] + clip.m[1 +4* 0], clip.m[3 +4* 1] + clip.m[1 +4* 1], clip.m[3 +4* 2] + clip.m[1 +4* 2]);
    frustum.planes[2].d      = clip.m[3 +4* 3] + clip.m[1 +4* 3];
    // Haut
    frustum.planes[3].normal = Vec3(clip.m[3 +4* 0] - clip.m[1 +4* 0], clip.m[3 +4* 1] - clip.m[1 +4* 1], clip.m[3 +4* 2] - clip.m[1 +4* 2]);
    frustum.planes[3].d      = clip.m[3 +4* 3] - clip.m[1 +4* 3];
    // Near (Proche : -1 <= z en espace homogène OpenGL)
    frustum.planes[4].normal = Vec3(clip.m[3 +4* 0] + clip.m[2 +4* 0], clip.m[3 +4* 1] + clip.m[2 +4* 1], clip.m[3 +4* 2] + clip.m[2 +4* 2]);
    frustum.planes[4].d      = clip.m[3 +4* 3] + clip.m[2 +4* 3];
    // Far (Lointain : z <= 1 en espace homogène OpenGL)
    frustum.planes[5].normal = Vec3(clip.m[3 +4* 0] - clip.m[2 +4* 0], clip.m[3 +4* 1] - clip.m[2 +4* 1], clip.m[3 +4* 2] - clip.m[2 +4* 2]);
    frustum.planes[5].d      = clip.m[3 +4* 3] - clip.m[2 +4* 3];

    // Normalisation indispensable pour le calcul exact des boîtes englobantes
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
    // Calcul du centre et des demi-extensions de la boîte
    Vec3 center  = (box.max + box.min) * 0.5f;
    Vec3 extents = (box.max - box.min) * 0.5f;

    for (const auto& plane : frustum.planes) {
        // Projection du rayon de l'AABB sur la normale du plan (toujours positif)
        float projectionRadius = extents.x * std::abs(plane.normal.x) +
                                 extents.y * std::abs(plane.normal.y) +
                                 extents.z * std::abs(plane.normal.z);

        // Si le centre de la boîte est plus loin derrière le plan que son propre rayon,
        // la boîte est intégralement en dehors du frustum.
        if (plane.distance(center) < -projectionRadius) {
            return false;
        }
    }

    // La boîte est visible (partiellement ou totalement)
    return true;
}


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
    {0.0f, 0.0f, -1.0f}, // Avant
    {0.0f, 0.0f, 1.0f},  // Arrière
    {0.0f, -1.0f, 0.0f}, // Bas
    {0.0f, 1.0f, 0.0f},  // Haut
    {-1.0f, 0.0f, 0.0f}, // Gauche
    {1.0f, 0.0f, 0.0f}   // Droite
};

const unsigned cubeFacesIndices[6][6] = {
    {0,1,2, 1,3,2}, // Face Avant  (Z min)
    {4,6,5, 5,6,7}, // Face Arrière (Z max)
    {0,4,1, 1,4,5}, // Face Bas     (Y min)
    { 2,3,6, 3,7,6}, // Face Haut    (Y max)
    {0,2,4, 2,6,4}, // Face Gauche  (X min)
    {1,5,3, 3,5,7}  // Face Droite  (X max)
};
RasterizedOctree OctreeRasterizer::rasterizeNodes(const std::vector<const OctreeNode*>& nodes, const ViewPoint& view) {
    RasterizedOctree result;
    result.width = width_; result.height = height_;
    moc_->SetNearClipPlane(0.1f);
    moc_->ClearBuffer();
    const Mat4 clip = view.worldToClip();
    std::array<ClipVertex, 8> vertices{};

    for (const OctreeNode* node : nodes) {

        if (!node || !node->occupied) continue;
        // Reprenez vos vraies bornes d'origine (SANS le shrink de 0.9)
        const auto points = corners(node->bounds);
        for (std::size_t i = 0; i < points.size(); ++i) {
            vertices[i] = transform(points[i], clip);
        }

        std::vector<uint> indices;
        // Calcul du vecteur allant du centre du nœud vers la caméra (en World Space)
        Vec3 nodeCenter = (node->bounds.min + node->bounds.max) * 0.5f;
        Vec3 toCamera = view.cameraPosition() - nodeCenter;


        // On cherche quelles faces regardent la caméra (produit scalaire > 0)
        for (int f = 5; f >= 0; --f) {
            float dot = faceNormales[f].x * toCamera.x +
                        faceNormales[f].y * toCamera.y +
                        faceNormales[f].z * toCamera.z;

            if (dot > 0.0f)
            { // La face est orientée vers la caméra !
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
            if (state == MaskedOcclusionCulling::VISIBLE) result.visibleEmptyLeaves.push_back(node);
            else if (state == MaskedOcclusionCulling::OCCLUDED) result.occludedEmptyLeaves.push_back(node);
        }
    result.depth.resize(static_cast<std::size_t>(width_) * height_);
    moc_->ComputePixelDepthBuffer(result.depth.data(), false);
    return result;
}
using namespace std;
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

RasterizedOctree OctreeRasterizer::rasterize(OcclusionOctree& tree, const ViewPoint& view) {
    return rasterizeNodes(visibleCells(tree, view), view);
}
RasterizedOctree OctreeRasterizer::renderFrontToBack(const CompiledOctree& tree, const ViewPoint& view)  {
    moc_->ClearBuffer();
    RasterizedOctree result;
    if (tree.nodeCount()==0) return result;
    const Mat4 clip = view.worldToClip();
    const Frustum frustum = extractFrustum(clip);
    moc_->SetNearClipPlane(0.0001);
    const Vec3 cameraPos = view.cameraPosition();
    // Lance le parcours récursif à partir de la racine (toujours à l'index 0)
    renderNodeRecursive(tree, 0, cameraPos, frustum, clip);

    result.width = width_; result.height = height_;


    result.depth.resize(static_cast<std::size_t>(width_) * height_);
    moc_->ComputePixelDepthBuffer(result.depth.data(), false);
    return result;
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
RasterizedOctree OctreeRasterizer::renderFrontToBack(CompiledGraph& graph,const CompiledOctree& tree, const ViewPoint& view)  {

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

                                if( (dist2cam<1) ||(faresttW>0.0001f&& moc_->TestRectAgainstPortalBuffer(xmin, ymin, xmax, ymax)))// == MaskedOcclusionCulling::VISIBLE)
                            renderNodeRecursive(tree, nodeid, cameraPos, frustum, clip);
                        }
                    }
                });
            });
        });
    };

    RasterizedOctree result;

    const Mat4 clip = view.worldToClip();
    const Frustum frustum = extractFrustum(clip);
    moc_->SetNearClipPlane(0.0001);
    moc_->ClearBuffer();

    //init portalmask to 1
    uint portalmasksize = moc_->GetPortalMaskBufferWordCount();
    uint * portalmask=new uint[portalmasksize];
    // uint * portalmask2=new uint[portalmasksize];
    memset(portalmask,0xFFFFFFFF,sizeof(uint)*portalmasksize);
    //for(int i=0; i<portalmasksize;i++)portalmask[i]=0xFFFFFFFF;
    // for(int i=0; i<portalmasksize;i++)portalmask2[i]=0xFFFFFFFF;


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
            if(d2<9)//DEBUG FOKFOFKFOKF
                graph.currentcell=&c;
        }
    }
    else if(!graph.currentcell->bounds.contains(cameraPos)){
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
        unsigned int* inherited_mask; // Le masque spécifique hérité pour cette branche
        float distance_to_camera;
        //BFSTask(CompiledGraphNode*n,float d):cell(n),distance_to_camera(d){};
        // Comparateur pour trier du plus proche au plus loin (Min-Heap)
        bool operator>(const BFSTask& other) const {
            return distance_to_camera > other.distance_to_camera;
        }
    };
    if(!graph.currentcell->bounds.contains(cameraPos))
        std::cerr<<"no  current cell found"<<std::endl;

    // Déclaration de la file d'attente prioritaire
    std::priority_queue<BFSTask, std::vector<BFSTask>, std::greater<BFSTask>> bfs_queue;

    std::vector<CompiledGraphNode*> candidatecells;



    auto drawportals=[&](CompiledGraphNode&currentcell, unsigned int* cur_inherited_mask,float dist )->void{
        candidatecells.clear();
        // On prépare un conteneur pour fusionner tous les portails de CETTE cellule
      //  unsigned int* local_cell_portals = new unsigned int[portalmasksize];
      //  memset(local_cell_portals, 0, portalmasksize * sizeof(unsigned int)); // Initialisé à 0 (opaque)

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

            // 3. Projection directe des 8 sommets (déroulée pour le cache CPU)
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

            // 6. Recherche ultra-rapide des extrêmes NDC
            float xmin = std::min({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
            float xmax = std::max({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
            float ymin = std::min({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
            float ymax = std::max({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
            float faresttW =std::max({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
            float nearestW =std::min({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
            //   nearestW=std::max(0.0001f, nearestW);
            //   if(faresttW>0.0001f && moc_->TestRect(xmin, ymin, xmax, ymax, nearestW) == MaskedOcclusionCulling::VISIBLE)

            // if(!( nearestW<0.0001f|| moc_->TestRect(xmin, ymin, xmax, ymax, std::max(0.0001f, nearestW)) == MaskedOcclusionCulling::VISIBLE))
            //     continue;

            CompiledGraphNode*nextcell=nullptr;
            for(auto&l:portal.link)
            {
                nextcell = &graph.cell(l);
                if(&graph.cell(l) != &currentcell) break;
            }
            if(nextcell->visited) continue;
            candidatecells.emplace_back(nextcell);
            if (!portal.boundpointsind.empty()) {
                // auto distv= (cameraPos-portal.bounds.center());
                MaskedOcclusionCulling::VertexLayout SoAVertexLayout(12, 4, 8);// (sizeof(float), 3 * sizeof(float), 6 * sizeof(float));

                auto starti=0;//portal.boundlodcount[lodselected];
                auto endi=portal.boundpointsind.size();//.boundlodcount[lodselected+1];
                if(starti!=endi)
                    moc_->RenderTrianglesToPortalBuffer(
                        reinterpret_cast<const float *>(portal.boundpointsvert.data()),
                        &portal.boundpointsind[starti], //node.boundpointsind
                        (endi-starti)/3, //node.boundpointsind.size() / 3,
                        clip.m,
                        MaskedOcclusionCulling:: BACKFACE_NONE,//CCW,
                        MaskedOcclusionCulling::CLIP_PLANE_ALL,
                        cur_inherited_mask,//   cur_inherited_mask,
                        SoAVertexLayout);
                // OR current portalbuffer with local_cell_portals
                //  moc_->CombinePortalBuffers(local_cell_portals);
                dynamic_portal_opened = true;
            }
        }
        if (!dynamic_portal_opened) {
          //  delete[] cur_inherited_mask;
           // delete[] local_cell_portals;
            return;
        }

        //get current portal buffer as next mask
     //   memcpy(local_cell_portals,moc_->GetPortalMaskBuffer(),sizeof(uint)*portalmasksize);
        std::cerr<<"adding "<<candidatecells.size()<<" in frustum cells on "<<currentcell.portalpointers.size()<<std::endl;
        for(auto &next_cell:candidatecells){


            renderGridFrontToBack(*next_cell,cameraPos,tree,frustum,clip, dist+1);

            unsigned int* next_branch_mask = new unsigned int[portalmasksize];
            memcpy(next_branch_mask, moc_->GetPortalMaskBuffer(), portalmasksize * sizeof(unsigned int));
            bfs_queue.push({next_cell, next_branch_mask, dist+1});
        }
       // delete[] cur_inherited_mask;
      //  delete[] local_cell_portals;
    };

    std::vector< CompiledGraphNode*> neighbors;
    std::vector<CompiledGraphNode*> visitedcells;



    renderGridFrontToBack(*graph.currentcell,cameraPos,tree,frustum,clip,0);
    // for(auto&nodeid:graph.currentcell->octNodes)
    // {
    //     renderNodeRecursive(tree, nodeid, cameraPos, frustum, clip);
    //     auto node=tree.node(nodeid);
    //     node.visited=true;
    //     visitednodes.push_back(&node);
    // }


    //DRaw portals
    drawportals(*graph.currentcell,portalmask,0);
    delete [] portalmask;
    // for(auto &n:neighbors){
    //     unsigned int* next_branch = new unsigned int[portalmasksize];
    //     memcpy(next_branch, portalmask, portalmasksize * sizeof(unsigned int));
    //      bfs_queue.push({n, next_branch, 1});
    // }

    //auto drawGraphCell=[&](auto &&self, CompiledGraphNode&currentcell)->void
    bool recurs=true;
    if(recurs)   while(!bfs_queue.empty())
        {
            auto current=bfs_queue.top();
            auto &currentcell=*current.cell;
            auto &currentdist=current.distance_to_camera;
            unsigned int* cur_inherited_mask = current.inherited_mask;

            //DEBUG
            //   if(currentdist>1)break;

            bfs_queue.pop();
            if (currentcell.visited) {
                delete[] cur_inherited_mask; // Nettoyage de la mémoire si déjà visité
                continue;
            }

            currentcell.visited = true;
            visitedcells.push_back(&currentcell);

            // for(auto &nodeid:currentcell.octNodes){
            //     auto node=tree.node(nodeid);
            //     if(node.visited)continue;
            //     //test oct bounds against drawn portals
            //     float xMin = node.bounds.min.x, xMax = node.bounds.max.x;//+theta*extents.x;
            //     float yMin = node.bounds.min.y, yMax = node.bounds.max.y;//+theta*extents.x;
            //     float zMin = node.bounds.min.z, zMax = node.bounds.max.z;//+theta*extents.x;

            //     ClipVertex q0 = transform(Vec3(xMin, yMin, zMin) , clip);
            //     ClipVertex q1 = transform(Vec3(xMax, yMin, zMin) , clip);
            //     ClipVertex q2 = transform(Vec3(xMin, yMax, zMin) , clip);
            //     ClipVertex q3 = transform(Vec3(xMax, yMax, zMin) , clip);
            //     ClipVertex q4 = transform(Vec3(xMin, yMin, zMax) , clip);
            //     ClipVertex q5 = transform(Vec3(xMax, yMin, zMax) , clip);
            //     ClipVertex q6 = transform(Vec3(xMin, yMax, zMax) , clip);
            //     ClipVertex q7 = transform(Vec3(xMax, yMax, zMax) , clip);

            //     float iw0 = 1.0f / q0.w; float iw1 = 1.0f / q1.w; float iw2 = 1.0f / q2.w; float iw3 = 1.0f / q3.w;
            //     float iw4 = 1.0f / q4.w; float iw5 = 1.0f / q5.w; float iw6 = 1.0f / q6.w; float iw7 = 1.0f / q7.w;

            //     // extremas NDC
            //     float xmin = std::min({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
            //     float xmax = std::max({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
            //     float ymin = std::min({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
            //     float ymax = std::max({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
            //     float faresttW =std::max({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
            //     float nearestW =std::min({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
            //     node.visited=true;
            //     visitednodes.push_back(&node);
            //      if( faresttW>0.0001f&& moc_->TestRectAgainstPortalBuffer(xmin, ymin, xmax, ymax))// == MaskedOcclusionCulling::VISIBLE)
            //     {
            //         renderNodeRecursive(tree, nodeid, cameraPos, frustum, clip);

            //     }
            //     //    else{  std::cerr<<"culling cotree node against portal"<<std::endl;    }
            // }

            /// render Gridnodes from front to back

            // moc_->ClearPortalBuffer();
            //DRaw portals
            drawportals(currentcell,cur_inherited_mask,currentdist);

            delete [] cur_inherited_mask;
        }



    //cleaning
    for(auto&v:visitedcells)v->visited=false;
    for(auto&v:visitednodes)v->visited=false;
    // delete[] portalmask;

    result.width = width_; result.height = height_;


    result.depth.resize(static_cast<std::size_t>(width_) * height_);
  moc_->ComputePixelDepthBuffer(result.depth.data(), false);
     // moc_->ComputePixelPortalBuffer(result.depth.data(), false);
    return result;
}
std::array<ClipVertex, 8> vertices{};
std::array<uint, 36> indices{};
RasterizedOctree OctreeRasterizer::rasterize(const CompiledOctree& tree, const ViewPoint& view) {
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
            // Reprenez vos vraies bornes d'origine (SANS le shrink de 0.9)
            const auto points = corners(node.bounds);
            for (std::size_t i = 0; i < points.size(); ++i)
            {
                vertices[i] = transform(points[i], clip);
            }

           // std::array<uint, 36> indices{};
            uint curidx = 0;
            // Calcul du vecteur allant du centre du nœud vers la caméra (en World Space)
            Vec3 nodeCenter = (node.bounds.min + node.bounds.max) * 0.5f;
            Vec3 toCamera = pos - nodeCenter;

            // On cherche quelles faces regardent la caméra (produit scalaire > 0)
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

            // 3. Projection directe des 8 sommets (déroulée pour le cache CPU)
            ClipVertex q0 = transform(openu::Vec3(xMin, yMin, zMin) , clip);
            ClipVertex q1 = transform(Vec3(xMax, yMin, zMin) , clip);
            ClipVertex q2 = transform(Vec3(xMin, yMax, zMin) , clip);
            ClipVertex q3 = transform(Vec3(xMax, yMax, zMin) , clip);
            ClipVertex q4 = transform(Vec3(xMin, yMin, zMax) , clip);
            ClipVertex q5 = transform(Vec3(xMax, yMin, zMax) , clip);
            ClipVertex q6 = transform(Vec3(xMin, yMax, zMax) , clip);
            ClipVertex q7 = transform(Vec3(xMax, yMax, zMax) , clip);

                // Stratégie de repli conservative à plein écran (identique à votre code)
                // visible= rasterizer->moc_->TestRect(-1.0f, -1.0f, 1.0f, 1.0f, 0.0001f) == MaskedOcclusionCulling::VISIBLE;
                // 5. Division perspective immédiate (plus besoin de tester si q.w > 0)
                float iw0 = 1.0f / q0.w; float iw1 = 1.0f / q1.w; float iw2 = 1.0f / q2.w; float iw3 = 1.0f / q3.w;
                float iw4 = 1.0f / q4.w; float iw5 = 1.0f / q5.w; float iw6 = 1.0f / q6.w; float iw7 = 1.0f / q7.w;

                // 6. Recherche ultra-rapide des extrêmes NDC
                float xmin = std::min({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
                float xmax = std::max({q0.x * iw0, q1.x * iw1, q2.x * iw2, q3.x * iw3, q4.x * iw4, q5.x * iw5, q6.x * iw6, q7.x * iw7});
                float ymin = std::min({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
                float ymax = std::max({q0.y * iw0, q1.y * iw1, q2.y * iw2, q3.y * iw3, q4.y * iw4, q5.y * iw5, q6.y * iw6, q7.y * iw7});
                float faresttW =std::max({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
                float nearestW =std::min({q0.w, q1.w, q2.w, q3.w, q4.w, q5.w, q6.w, q7.w});
             //   nearestW=std::max(0.0001f, nearestW);
             //   if(faresttW>0.0001f && moc_->TestRect(xmin, ymin, xmax, ymax, nearestW) == MaskedOcclusionCulling::VISIBLE)

                if( nearestW<0.0001f|| moc_->TestRect(xmin, ymin, xmax, ymax, std::max(0.0001f, nearestW)) == MaskedOcclusionCulling::VISIBLE)
            // float xmin, ymin, xmax, ymax, nearestW;
            // xmin = ymin = std::numeric_limits<float>::infinity();
            // xmax = ymax = -std::numeric_limits<float>::infinity();
            // nearestW = std::numeric_limits<float>::infinity();
            // bool front = false, behind = false;
            // for (const Vec3& p : corners(node.bounds)) {
            //     const ClipVertex q = transform(p, clip);
            //     if (q.w > 0.0f) {
            //         front = true;
            //         xmin = std::min(xmin, q.x / q.w); xmax = std::max(xmax, q.x / q.w);
            //         ymin = std::min(ymin, q.y / q.w); ymax = std::max(ymax, q.y / q.w);
            //         nearestW = std::min(nearestW, q.w);
            //     } else behind = true;
            // }
            // if (!front)  continue;
            // if (behind) { xmin = -1.0f; ymin = -1.0f; xmax = 1.0f; ymax = 1.0f; nearestW = 0.0001f; }
            // if( moc_->TestRect(xmin, ymin, xmax, ymax, nearestW) == MaskedOcclusionCulling::VISIBLE)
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
    RasterizedOctree result;
    result.width = width_; result.height = height_;
    //
    std::cout<<nbvisibles<<std::endl;


    result.depth.resize(static_cast<std::size_t>(width_) * height_);
    moc_->ComputePixelDepthBuffer(result.depth.data(), false);
    return result;
}

void OctreeRasterizer::renderNodeRecursive(const CompiledOctree& tree, NodeId id, const Vec3& cameraPos, const Frustum& frustum, const Mat4& clip) {
    //if (id == InvalidNode) return;

    const CompiledNode& node =tree.node(id);

    if (!aabbIntersectsFrustum(node.bounds, frustum)) {
        return;
    }
    if (!node.boundpointsind.empty()) {
        auto distv= (cameraPos-node.bounds.center());
        auto dist = sqrt(distv.x*distv.x+distv.y*distv.y+distv.z*distv.z)
                    - (node.bounds.max.x-node.bounds.min.x)*0.5f;

        MaskedOcclusionCulling::VertexLayout SoAVertexLayout(12, 4, 8);// (sizeof(float), 3 * sizeof(float), 6 * sizeof(float));
        unsigned int lodselected=0;// (int)(0.05f*dist);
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
            // Calcul du vecteur allant du centre du nœud vers la caméra (en World Space)
            Vec3 nodeCenter = (node.bounds.min + node.bounds.max) * 0.5f;
            Vec3 toCamera = cameraPos - nodeCenter;

            // On cherche quelles faces regardent la caméra (produit scalaire > 0)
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
    // nearestW=std::max(0.0001f, nearestW);
    // if(faresttW>0.0001f && moc_->TestRect(xmin, ymin, xmax, ymax, nearestW) == MaskedOcclusionCulling::VISIBLE)

    if( nearestW<0.0001f|| moc_->TestRect(xmin, ymin, xmax, ymax, std::max(0.001f, nearestW)) == MaskedOcclusionCulling::VISIBLE)
    {
        // 3. C'est un nœud interne : Calcul de l'ordre de visite des 8 enfants (Front-to-Back)
        Vec3 center = node.bounds.center();

        // Détermination de l'index de l'enfant dans lequel se trouve la caméra par rapport au centre
        std::uint8_t closestChildIndex = 0;
        if (cameraPos.x >= center.x) closestChildIndex |= 1u;
        if (cameraPos.y >= center.y) closestChildIndex |= 2u;
        if (cameraPos.z >= center.z) closestChildIndex |= 4u;

        // L'opérateur XOR (^) applique l'ordre optimal du plus proche au plus lointain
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
