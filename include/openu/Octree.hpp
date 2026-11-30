#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#include <unordered_map>

#include <queue>
#include <set>
#include <unordered_set>
#include <memory.h>

namespace openu {

struct Vec3 {
    float x = 0, y = 0, z = 0;
    Vec3() = default;
    Vec3(float x_, float y_, float z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& v) const { return {x + v.x, y + v.y, z + v.z}; }
    Vec3 operator-(const Vec3& v) const { return {x - v.x, y - v.y, z - v.z}; }
    Vec3 operator*(float s) const { return {x * s, y * s, z * s}; }
    Vec3 operator/(float s) const { return {x / s, y / s, z / s}; }
    bool operator==(const Vec3& v) const {
        return x==v.x&&y==v.y&&z==v.z;
    } bool operator!=(const Vec3& v) const {
        return x!=v.x||y!=v.y||z!=v.z;
    }
};

struct Mat4 {
    float m[16]{};
    Mat4 transposed() const {
        Mat4 out{};
        for (int row = 0; row < 4; ++row) {
            for (int col = 0; col < 4; ++col) {
                out.m[col * 4 + row] = m[row * 4 + col];
            }
        }
        return out;
    }
    static Mat4 identity() {
        Mat4 out{};
        out.m[0] = 1.0f; out.m[5] = 1.0f; out.m[10] = 1.0f; out.m[15] = 1.0f;
        return out;
    }

    Mat4 operator*(const Mat4& rhs) const {
        Mat4 out{};
        for (int row = 0; row < 4; ++row) {
            for (int col = 0; col < 4; ++col) {
                float sum = 0.0f;
                for (int k = 0; k < 4; ++k) {
                    sum += m[row +4* k] * rhs.m[k +4* col];
                }
                out.m[row +4* col] = sum;
            }
        }
        return out;
    }

    Vec3 transformPoint(const Vec3& p) const {
        const float x = m[0] * p.x + m[4] * p.y + m[8] * p.z + m[12];
        const float y = m[1] * p.x + m[5] * p.y + m[9] * p.z + m[13];
        const float z = m[2] * p.x + m[6] * p.y + m[10] * p.z + m[14];
        const float w = m[3] * p.x + m[7] * p.y + m[11] * p.z + m[15];
        if (std::abs(w) > 1e-6f) return {x / w, y / w, z / w};
        return {x, y, z};
    }
};

struct Triangle {
    Vec3 a, b, c;
    Triangle() = default;
    Triangle(Vec3 a_, Vec3 b_, Vec3 c_) : a(a_), b(b_), c(c_) {}
};

struct AABB {

    Vec3 min{std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity()},
         max{-std::numeric_limits<float>::infinity(), -std::numeric_limits<float>::infinity(), -std::numeric_limits<float>::infinity()};

    Vec3 center() const { return (min + max) * 0.5f; }

    // bool operator<(const AABB& rhs) const  
    // {if (min!=rhs.min) return min<rhs.min; else return max<rhs.max;}
    void expandBy(const AABB&t){
        min.x = std::min(t.min.x, min.x);
        min.y = std::min(t.min.y, min.y);
        min.z = std::min(t.min.z, min.z);
        max.x = std::max(t.max.x, max.x);
        max.y = std::max(t.max.y, max.y);
        max.z = std::max(t.max.z, max.z);
    }
    void expandBy(const Vec3&t){
        min.x = std::min(t.x, min.x);
        min.y = std::min(t.y, min.y);
        min.z = std::min(t.z, min.z);
        max.x = std::max(t.x, max.x);
        max.y = std::max(t.y, max.y);
        max.z = std::max(t.z, max.z);
    }

    bool intersects(const AABB& b) const {
        return min.x <= b.max.x && max.x >= b.min.x &&
               min.y <= b.max.y && max.y >= b.min.y &&
               min.z <= b.max.z && max.z >= b.min.z;
    }

    bool contains(const AABB& b) const {
        return min.x <= b.min.x && max.x >= b.max.x &&
               min.y <= b.min.y && max.y >= b.max.y &&
               min.z <= b.min.z && max.z >= b.max.z;
    }

    bool contains(const Vec3& p) const {
        return p.x >= min.x && p.x <= max.x && p.y >= min.y && p.y <= max.y &&
               p.z >= min.z && p.z <= max.z;
    }

    bool intersectsTriangle(const Triangle& t) const {
        const Vec3 center = this->center();
        const Vec3 half = {(max.x - min.x) * 0.5f, (max.y - min.y) * 0.5f, (max.z - min.z) * 0.5f};
        const Vec3 v[3] = {t.a - center, t.b - center, t.c - center};
        const Vec3 e[3] = {v[1] - v[0], v[2] - v[1], v[0] - v[2]};

        const auto separated = [&](const Vec3& axis) {
            const float n2 = axis.x * axis.x + axis.y * axis.y + axis.z * axis.z;
            if (n2 < 1e-12f) return false;
            const float p0 = v[0].x * axis.x + v[0].y * axis.y + v[0].z * axis.z;
            const float p1 = v[1].x * axis.x + v[1].y * axis.y + v[1].z * axis.z;
            const float p2 = v[2].x * axis.x + v[2].y * axis.y + v[2].z * axis.z;
            const float radius = half.x * std::abs(axis.x) + half.y * std::abs(axis.y) + half.z * std::abs(axis.z);
            return std::min({p0, p1, p2}) > radius || std::max({p0, p1, p2}) < -radius;
        };

        if (separated({1, 0, 0}) || separated({0, 1, 0}) || separated({0, 0, 1})) return false;
        const Vec3 normal = {e[0].y * e[1].z - e[0].z * e[1].y,
                             e[0].z * e[1].x - e[0].x * e[1].z,
                             e[0].x * e[1].y - e[0].y * e[1].x};
        if (separated(normal)) return false;

        const Vec3 axes[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        for (const Vec3& edge : e) {
            for (const Vec3& boxAxis : axes) {
                const Vec3 axis = {edge.y * boxAxis.z - edge.z * boxAxis.y,
                                   edge.z * boxAxis.x - edge.x * boxAxis.z,
                                   edge.x * boxAxis.y - edge.y * boxAxis.x};
                if (separated(axis)) return false;
            }
        }
        return true;
    }
};

enum class Axis : std::uint8_t { X, Y, Z };
enum class Direction : std::uint8_t { Negative, Positive };

enum class Face : std::uint8_t {
    NegX,
    PosX,
    NegY,
    PosY,
    NegZ,
    PosZ
};
struct GraphNode;
struct Portal
{
    AABB bounds;
   GraphNode * links[2]{nullptr,nullptr};
   std::vector<Vec3> portalGeometryVertices;
   std::vector<uint> portalGeometryIndices;
};
//helper Class for int voxel space used in octree floodfill
struct BoxI {
    int id;
    uint x_min = std::numeric_limits<uint>::max(), y_min = std::numeric_limits<uint>::max(), z_min = std::numeric_limits<uint>::max();
    uint x_max = std::numeric_limits<uint>::min(), y_max = std::numeric_limits<uint>::min(), z_max = std::numeric_limits<uint>::min(); // Bornes incluses

    int get_volume() const {
        //assert(x_max>x_min &&y_max > y_min  &&z_max > z_min );
        return (x_max - x_min + 1) * (y_max - y_min + 1) * (z_max - z_min + 1);
    }
    bool operator==(const BoxI& other) const {
        return id == other.id;
    }
    bool valid(const uint& _max) const {
        return x_max< _max && x_min < _max && y_max< _max && y_min < _max &&z_max< _max && z_min < _max ;
    }
    void expandBy(const BoxI&other){
        x_min=std::min(x_min, other.x_min);
        y_min=std::min(y_min, other.y_min);
        z_min=std::min(z_min, other.z_min);

        x_max=std::max(x_max, other.x_max);
        y_max=std::max(y_max, other.y_max);
        z_max=std::max(z_max, other.z_max);
    }
};
struct OctreeNode;
//hierarchical Graph
struct GraphNode {
    GraphNode * parent {nullptr};
    std::vector<Portal * > links {};
    std::vector<std::unique_ptr<GraphNode> > children {};
    uint32_t label;
    AABB bounds{};
    GraphNode(GraphNode*parentr):parent(parentr){}
    std::set<OctreeNode*> octNodes;
    std::vector<OctreeNode*> octGrid;//spatial grid of octree leaves
    uint griddims[3];
    //generation runtime
    //BoxI ibox;
};

struct OctreeNode {
    using ChildCode = std::uint8_t;
    static constexpr ChildCode X = 1u;
    static constexpr ChildCode Y = 2u;
    static constexpr ChildCode Z = 4u;

    AABB bounds{};
    OctreeNode* parent = nullptr;
    std::array<std::unique_ptr<OctreeNode>, 8> children{};
    ChildCode localMorton = 0; // bit 0 X, bit 1 Y, bit 2 Z
    std::uint8_t depth = 0;
    bool occupied = false;

    //Occlusion Geometry (classic MOC render)
    //bounds of cells (interface occupied/unoccupied geometry - neigbhor dependant-)
    std::vector<Vec3> boundpointsvert;
    std::vector<uint> boundpointsind;
    std::vector<uint> boundlodcount;//nblod limit of lods in vert indices
    
    //generation runtime
    BoxI ibox;
    //
    //PVS data (objectids)
    //std::vector<uint32_t> objectids;

    ///generate graph from octree (need solidified octree)
    /// merge coalescent exterior cubic nodes into AABB boxes
    void generateOptimizedGraph(GraphNode*graph, uint8_t maxDepth);
    
    void buildBoundGeometry(int level, const uint8_t maxdepth) {
        if(level==0 || terminal()) buildselfBoundGeometry(level, maxdepth);
        else for(auto &c: children) c->buildBoundGeometry(level-1, maxdepth);
    }
    ///build Bound Geometry recursively
    ///leafs occupied: generate interface occupied/unoccupied of cell (neigbhor dependant)
    /// non terminal (aggregate boundpointsvert and boundpointsind and remove duplicate vertices)
    /// return true if maxdepth-1 terminal have been reached
    bool buildselfBoundGeometry(const uint8_t targetlevel,const uint8_t maxdepth) ;
    bool terminal() const { return children[0] == nullptr; }
    static ChildCode mask(Axis axis) { return axis == Axis::X ? X : axis == Axis::Y ? Y : Z; }

    OctreeNode* getNeighbor(Axis axis, Direction direction) const {
        const ChildCode bit = mask(axis);
        const bool positive = direction == Direction::Positive;
        const OctreeNode* pivot = this;

        while (pivot->parent != nullptr) {
            const bool onPositiveSide = (pivot->localMorton & bit) != 0;
            if (onPositiveSide != positive) break;
            pivot = pivot->parent;
        }
        if (pivot->parent == nullptr) return nullptr;

        OctreeNode* result = pivot->parent->children[pivot->localMorton ^ bit].get();
        if (!result) return nullptr;

        std::vector<ChildCode> suffix;
        for (const OctreeNode* n = this; n != pivot; n = n->parent) suffix.push_back(n->localMorton);
        std::reverse(suffix.begin(), suffix.end());

        for (ChildCode code : suffix) {
            if (result->terminal()) break;
            //const ChildCode next = static_cast<ChildCode>((code & ~bit) | (positive ? 0 : bit));

            // CORRECTION : Il faut impérativement inverser le bit de l'axe pour rester sur la face miroir
            const ChildCode next = static_cast<ChildCode>(code ^ bit);
            if (!result->children[next]) break;
            result = result->children[next].get();
        }
        return result;
    }

    void getNeighbors(Axis axis, Direction direction, std::vector<const OctreeNode*>& out) const {
        const ChildCode bit = mask(axis);
        const bool positive = direction == Direction::Positive;
        const OctreeNode* pivot = this;

        // 1. Remontée pour trouver l'ancêtre commun contenant le voisin
        while (pivot->parent != nullptr) {
            const bool onPositiveSide = (pivot->localMorton & bit) != 0;

            // Si on cherche dans la direction Positive et qu'on est sur la face Négative (0)
            // OU si on cherche dans la direction Négative et qu'on est sur la face Positive (bit)
            if (onPositiveSide != positive) {
                break; // On s'arrête ICI. pivot est le bon nœud.
            }
            pivot = pivot->parent;
        }

        // Si on a atteint la racine sans avoir breaké, le voisin est hors de l'octree
        if (pivot->parent == nullptr) return;

        // 2. Passage à la branche voisine au niveau du parent du pivot
        ChildCode neighborLocalCode = pivot->localMorton ^ bit;
        OctreeNode* current = pivot->parent->children[neighborLocalCode].get();
        if (!current) return;

        // 3. Descente vers le niveau équivalent à "this"
        // On stocke le chemin (codes Morton) parcouru depuis le pivot jusqu'à "this"
        std::vector<ChildCode> suffix;
        for (const OctreeNode* n = this; n != pivot; n = n->parent) {
            suffix.push_back(n->localMorton);
        }
        std::reverse(suffix.begin(), suffix.end());

        // On descend en appliquant l'effet miroir sur l'axe concerné
        for (ChildCode code : suffix) {
            if (current->terminal()) break; // On s'arrête si le nœud voisin est une feuille (plus grand)

            // CORRECTION : Il faut impérativement inverser le bit de l'axe pour rester sur la face miroir
            const ChildCode next = static_cast<ChildCode>(code ^ bit);

            if (!current->children[next]) break;
            current = current->children[next].get();
        }

        // 4. Collecte de tous les sous-voisins (si le voisin est plus subdivisé)
        // Si on cherche à Droite (Positive), on récolte les enfants Gauches (0) du voisin
        const ChildCode targetValue = positive ? 0 : bit;
        collectLeavesFacing(current, bit, targetValue, out);
    }

private:
    static void collectLeavesFacing(const OctreeNode* node, ChildCode bit, ChildCode targetValue, std::vector<const OctreeNode*>& out) {
        if (!node) return;
        
        if (node->terminal()) {
            out.push_back(node);
            return;
        }

        // On ne descend que dans les enfants qui touchent la face du nœud d'origine
        for (size_t i = 0; i < 8; ++i) {
            if (node->children[i] && ((static_cast<ChildCode>(i) & bit) == targetValue)) {
                collectLeavesFacing(node->children[i].get(), bit, targetValue, out);
            }
        }
    }
};

class CompiledOctree;

class OcclusionOctree {
public:
    OcclusionOctree(AABB bounds, uint8_t maxDepth = 8, std::size_t maxTrianglesPerCell = 1)
        : maxDepth_(maxDepth), maxTrianglesPerCell_(std::max<std::size_t>(0, maxTrianglesPerCell)) {
        root_ = std::make_unique<OctreeNode>();
        root_->bounds = bounds;
    }

    OctreeNode* root() { return root_.get(); }
    const OctreeNode* root() const { return root_.get(); }
    void buildBoundGeometryFromLevel(uint8_t fromlevel);
    const OctreeNode* locate(const Vec3& p) const {
        const OctreeNode* node = root_.get();
        while (node && !node->terminal()) {
            const Vec3 center = node->bounds.center();
            std::uint8_t code = 0;
            if (p.x >= center.x) code |= OctreeNode::X;
            if (p.y >= center.y) code |= OctreeNode::Y;
            if (p.z >= center.z) code |= OctreeNode::Z;
            node = node->children[code].get();
            if (node == nullptr) break;
        }
        return node;
    }

    void insert(const Triangle& triangle) { insertTriangle(root_.get(), triangle); }
    void insert(const std::vector<Triangle>& triangles) { for (const auto& t : triangles) insert(t); }

    void leaves(std::vector<OctreeNode*>& out) { collectLeaves(root_.get(), out); }
    std::vector<OctreeNode*> leaves() { std::vector<OctreeNode*> out; leaves(out); return out; }

    std::size_t occupiedLeafCount() const { return countOccupied(root_.get()); }

    CompiledOctree* compile() const;

    /// floodfill unoccupied from start, tag interiors as occupied then erode interiors cells
    /// return unoccupied leaves count (result of floodfill from start) to hint if start has been correctly chosen
    unsigned int floodFillThenErode(OctreeNode* start, bool erode = true);
private:
    static AABB childBounds(const AABB& b, std::uint8_t code) {
        const Vec3 c = b.center();
        return {{(code & OctreeNode::X) ? c.x : b.min.x, (code & OctreeNode::Y) ? c.y : b.min.y, (code & OctreeNode::Z) ? c.z : b.min.z},
                {(code & OctreeNode::X) ? b.max.x : c.x, (code & OctreeNode::Y) ? b.max.y : c.y, (code & OctreeNode::Z) ? b.max.z : c.z}};
    }

    void insertTriangle(OctreeNode* node, const Triangle& triangle) {
        if (!node->bounds.intersectsTriangle(triangle)) return;
        if (node->terminal()) {
            node->occupied = true;
            if (node->depth < maxDepth_ ) subdivide(node ,triangle);
            return;
        }
        for (auto& child : node->children) insertTriangle(child.get(), triangle);
        refreshOccupied(node);
    }

    void subdivide(OctreeNode* node,const Triangle& triangle) {
        for (std::uint8_t i = 0; i < 8; ++i) {
            auto child = std::make_unique<OctreeNode>();
            child->parent = node; child->localMorton = i; child->depth = node->depth + 1;
            child->bounds = childBounds(node->bounds, i);
            node->children[i] = std::move(child);
        }
        for (auto& child : node->children) insertTriangle(child.get(), triangle);
        refreshOccupied(node);
    }

    static void refreshOccupied(OctreeNode* node) {
        node->occupied = false;
        for (const auto& child : node->children) if (child->occupied) { node->occupied = true; break; }
    }

    static void collectLeaves(OctreeNode* node, std::vector<OctreeNode*>& out) {
        if (node->terminal()) { out.push_back(node); return; }
        for (auto& child : node->children) collectLeaves(child.get(), out);
    }

    static std::size_t countOccupied(const OctreeNode* node) {
        if (node->terminal()) return node->occupied ? 1u : 0u;
        std::size_t count = 0; for (const auto& child : node->children) count += countOccupied(child.get()); return count;
    }

    std::unique_ptr<OctreeNode> root_;
    uint8_t maxDepth_;
    std::size_t maxTrianglesPerCell_;
};



using NodeId = std::uint32_t;
static constexpr NodeId InvalidNode = std::numeric_limits<NodeId>::max();
using GraphNodeId = std::uint32_t;
static constexpr GraphNodeId InvalidGraphNode = std::numeric_limits<NodeId>::max();
using PortalId = std::uint32_t;

struct CompiledGraphNode {
    AABB bounds{};
    //std::vector<NodeId> octNodes{};
    std::vector<NodeId> octGrid; //grid of octreenode indices
    uint gridDims[3];        //grid dimensions
    std::vector<PortalId> portalpointers{};
    bool visited{false};
};
struct CompiledPortal {
    AABB bounds{};
    std::array<GraphNodeId, 2> link{};
    std::vector<Vec3> boundpointsvert;
    std::vector<uint> boundpointsind;
};
//alignas(8)
struct CompiledNode {
    AABB bounds{};
    std::array<NodeId, 8> children{};
    std::array<std::uint32_t, 6> neighborBegin{};
    std::array<std::uint16_t, 6> neighborCount{};
    bool occupied = false;
    bool visited = false;
    //bounds of cells (interface occupied/unoccupied geometry - neigbhor dependant-)
    std::vector<Vec3> boundpointsvert;
    std::vector<uint> boundpointsind;
    std::vector<uint> boundlodcount;

};
// static_assert(std::is_trivially_copyable<CompiledNode>::value,
//     "Erreur : CompiledNode n'est plus trivialement copiable !");
// static_assert(sizeof(CompiledNode) == 120,
//     "Erreur : La taille de la structure a changé de manière inattendue !");

class CompiledGraph {
    friend class CompiledGraphSerializer;
public:
    //build the graph refering to octree refoctree
    static CompiledGraph* build(const CompiledOctree& refoctree,const GraphNode& tree);
    CompiledGraphNode* currentcell { nullptr };

    std::size_t cellCount() const { return nodes_.size(); }
    CompiledGraphNode& cell(GraphNodeId id) { return nodes_.at(id); }
    std::size_t portalCount() const { return nodes_.size(); }
    const CompiledPortal& portal(PortalId id) const { return portals_.at(id); }
    std::vector<CompiledGraphNode>& cells() { return nodes_; }
    const std::vector<CompiledPortal>& portals() const { return portals_; }
private:
    std::vector<CompiledGraphNode> nodes_;
    std::vector<CompiledPortal> portals_;
};

class CompiledOctree {
public:

friend class CompiledOctreeSerializer;
    CompiledOctree() = default;
    CompiledOctree(const CompiledOctree&) = delete;
    CompiledOctree& operator=(const CompiledOctree&) = delete;

    static CompiledOctree* build(const OcclusionOctree& tree);
    static CompiledOctree* buildLevelDown(const CompiledOctree& fineLevel) ;

    std::size_t nodeCount() const { return nodes_.size(); }
    const CompiledNode& node(NodeId id) const { return nodes_.at(id); }
    const std::vector<NodeId>& neighborStorage() const { return neighborStorage_; }

    NodeId locate(const Vec3& point) const {
        if (nodes_.empty()) return InvalidNode;
        NodeId current = 0;
        while (current < nodes_.size()) {
            const CompiledNode& node = nodes_[current];
            if (node.children[0] == InvalidNode) return current;
            const Vec3 center = node.bounds.center();
            std::uint8_t code = 0;
            if (point.x >= center.x) code |= 1u;
            if (point.y >= center.y) code |= 2u;
            if (point.z >= center.z) code |= 4u;
            current = node.children[code];
            if (current == InvalidNode) return InvalidNode;
        }
        return InvalidNode;
    }

private:
    std::vector<CompiledNode> nodes_;
    std::vector<NodeId> neighborStorage_;
    static constexpr std::array<std::pair<Axis, Direction>, 6> faces = {
        std::make_pair(Axis::X, Direction::Negative),
        std::make_pair(Axis::X, Direction::Positive),
        std::make_pair(Axis::Y, Direction::Negative),
        std::make_pair(Axis::Y, Direction::Positive),
        std::make_pair(Axis::Z, Direction::Negative),
        std::make_pair(Axis::Z, Direction::Positive)
    };
    static bool childTouchesParentFace(const AABB& child, const AABB& parent, std::size_t faceIndex) {
        const float eps = 1e-5f;
        switch (faceIndex) {
            case 0: return std::abs(child.min.x - parent.min.x) < eps; // Face X-
            case 1: return std::abs(child.max.x - parent.max.x) < eps; // Face X+
            case 2: return std::abs(child.min.y - parent.min.y) < eps; // Face Y-
            case 3: return std::abs(child.max.y - parent.max.y) < eps; // Face Y+
            case 4: return std::abs(child.min.z - parent.min.z) < eps; // Face Z-
            case 5: return std::abs(child.max.z - parent.max.z) < eps; // Face Z+
            default: return false;
        }
    }
};



// Structure temporaire pour regrouper les données pendant la fusion
struct ParentCandidate {
    AABB bounds;
    bool occupied = false;
    std::vector<NodeId> childrenIds; // Les indices (0 à 7) des enfants dans le niveau n
};
// 1. Définition du Hash pour vos AABB
struct BoundsHash {
    std::size_t operator()(const AABB& bounds) const {
        // On utilise le centre de la boîte, qui est unique pour chaque parent
        Vec3 c = bounds.center();
        
        // Extraction des bits des floats pour un hachage binaire pur
        std::uint32_t ix, iy, iz;
        memcpy(&ix, &c.x, sizeof(float));
        memcpy(&iy, &c.y, sizeof(float));
        memcpy(&iz, &c.z, sizeof(float));
        
        // Combinaison de hachage de type "std::hash_combine" (façon Boost)
        std::size_t seed = 0;
        auto hash_combine = [&seed](std::uint32_t val) {
            seed ^= std::hash<std::uint32_t>{}(val) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        };
        
        hash_combine(ix);
        hash_combine(iy);
        hash_combine(iz);
        
        return seed;
    }
};

// 2. Définition du comparateur d'égalité (indispensable pour std::unordered_map)
struct BoundsEqual {
    bool operator()(const AABB& lhs, const AABB& rhs) const {
        // Une petite tolérance (epsilon) est recommandée pour éviter les écarts de float
        const float eps = 1e-5f;
        return std::abs(lhs.min.x - rhs.min.x) < eps &&
               std::abs(lhs.min.y - rhs.min.y) < eps &&
               std::abs(lhs.min.z - rhs.min.z) < eps &&
               std::abs(lhs.max.x - rhs.max.x) < eps &&
               std::abs(lhs.max.y - rhs.max.y) < eps &&
               std::abs(lhs.max.z - rhs.max.z) < eps;
    }
};
// Fonction pour générer le niveau inférieur (plus grossier)
inline CompiledOctree* CompiledOctree::buildLevelDown(const CompiledOctree& fineLevel) {
    CompiledOctree* coarseLevel = new CompiledOctree();
    
    // Hash pour regrouper les nœuds enfants par leur boîte englobante parente
    // Clé : Centre de la boîte parente (ou une clé unique basée sur les coordonnées)
    // Pour l'exemple, on utilise un système de clé basé sur la boîte parente simulée
    auto getParentBounds = [](const AABB &childBounds)
    {
        AABB parent;
        // 1. Calculer la taille de la boîte enfant (le pas de la grille enfant)
        Vec3 childSize = childBounds.max - childBounds.min;
        // 2. La taille du parent est exactement le double
        Vec3 parentSize = childSize * 2.0f;
        // 3. Aligner le 'min' de l'enfant sur la grille du parent.
        // On ajoute un léger décalage (childSize * 0.5f) pour s'assurer que le centre
        // de l'enfant se projette au bon endroit, peu importe dans quel octant il se trouve.
        Vec3 center = childBounds.center();
        parent.min.x = std::floor(center.x / parentSize.x) * parentSize.x;
        parent.min.y = std::floor(center.y / parentSize.y) * parentSize.y;
        parent.min.z = std::floor(center.z / parentSize.z) * parentSize.z;
        // 4. Le 'max' du parent découle naturellement de sa taille
        parent.max = parent.min + parentSize;
        return parent;
    };

    // 1. Regrouper les nœuds fins par parent géométrique
    // Associe les coordonnées de la bounding box parente à son candidat
    // (Note : Dans une structure de production, utilisez une clé entière/hash unique pour vos Bounds)
    std::vector<ParentCandidate> parents;
    std::unordered_map<AABB, std::size_t,BoundsHash, BoundsEqual> boundsToParentIdx; 
    
    // Tableau pour savoir à quel parent appartient chaque nœud fin
    std::vector<std::size_t> childToParentMap(fineLevel.nodes_.size());

    for (NodeId i = 0; i < fineLevel.nodes_.size(); ++i) {
        AABB pBounds = getParentBounds(fineLevel.nodes_[i].bounds);
        
        std::unordered_map<AABB, std::size_t,BoundsHash, BoundsEqual>::iterator  it = boundsToParentIdx.find(pBounds);
        if (it == boundsToParentIdx.end()) {
            std::size_t newIdx = parents.size();
            boundsToParentIdx[pBounds] = newIdx;
            
            ParentCandidate p;
            p.bounds = pBounds;
            p.occupied = fineLevel.nodes_[i].occupied;
            p.childrenIds.push_back(i);
            parents.push_back(p);
            
            childToParentMap[i] = newIdx;
        } else {
            std::size_t pIdx = it->second;
            parents[pIdx].occupied |= fineLevel.nodes_[i].occupied; // Logique "Conservative"
            parents[pIdx].childrenIds.push_back(i);
            
            childToParentMap[i] = pIdx;
        }
    }

    // 2. Allouer les nœuds du niveau grossier
    coarseLevel->nodes_.resize(parents.size());
    for (std::size_t i = 0; i < parents.size(); ++i) {
        coarseLevel->nodes_[i].bounds = parents[i].bounds;
        coarseLevel->nodes_[i].occupied = parents[i].occupied;
        for (auto& child : coarseLevel->nodes_[i].children) child = InvalidNode;
    }

    // 3. Fusionner les voisins géométriquement sans appeler l'arbre d'origine
    std::vector<std::vector<NodeId>> coarseFaceNeighbors(parents.size() * 6);

    for (std::size_t i = 0; i < parents.size(); ++i) {
        const auto& pCandidate = parents[i];
        
        for (std::size_t f = 0; f < 6; ++f) {
            // Utiliser un set pour éviter les doublons de voisins (plusieurs enfants peuvent partager le même voisin)
            std::unordered_set<NodeId> uniqueCoarseNeighbors;
            
            for (NodeId childId : pCandidate.childrenIds) {
                // Étape CRITIQUE : Vérifier si cet enfant touche la face 'f' du parent.
                // (Si l'enfant est à l'intérieur de l'octree et ne touche pas la face externe 'f', 
                // ses voisins sur cette face sont ses frères, donc internes au parent -> On les ignore).
                if (!childTouchesParentFace(fineLevel.nodes_[childId].bounds, pCandidate.bounds, f)) {
                    continue; 
                }

                // Parcourir les voisins de l'enfant au niveau fin
                std::uint32_t start = fineLevel.nodes_[childId].neighborBegin[f];
                std::uint32_t count = fineLevel.nodes_[childId].neighborCount[f];
                
                for (std::uint32_t n = 0; n < count; ++n) {
                    NodeId fineNeighborId = fineLevel.neighborStorage_[start + n];
                    
                    // Trouver le parent de ce voisin fin
                    std::size_t coarseNeighborIdx = childToParentMap[fineNeighborId];
                    
                    // Si le parent du voisin n'est pas le nœud actuel lui-même, c'est un voisin valide !
                    if (coarseNeighborIdx != i) {
                        uniqueCoarseNeighbors.insert(static_cast<NodeId>(coarseNeighborIdx));
                    }
                }
            }

            // Ajouter les voisins uniques trouvés pour cette face
            auto& fNeighbors = coarseFaceNeighbors[i * 6 + f];
            for (NodeId cNeigh : uniqueCoarseNeighbors) {
                fNeighbors.push_back(cNeigh);
            }
        }
    }

    // 4. Copie finale dans le stockage linéaire du niveau grossier
    std::size_t totalNeighbors = 0;
    for (auto& v : coarseFaceNeighbors) totalNeighbors += v.size();
    coarseLevel->neighborStorage_.reserve(totalNeighbors);

    for (std::size_t i = 0; i < parents.size(); ++i) {
        for (std::size_t f = 0; f < 6; ++f) {
            coarseLevel->nodes_[i].neighborBegin[f] = static_cast<std::uint32_t>(coarseLevel->neighborStorage_.size());
            auto& neighbors = coarseFaceNeighbors[i * 6 + f];
            coarseLevel->nodes_[i].neighborCount[f] = static_cast<std::uint32_t>(neighbors.size());
            
            for (NodeId neighborId : neighbors) {
                coarseLevel->neighborStorage_.push_back(neighborId);
            }
        }
    }

    return coarseLevel;
}

inline CompiledOctree* CompiledOctree::build(const OcclusionOctree& tree)  {
    if (!tree.root()) return nullptr;

    CompiledOctree* outp = new CompiledOctree();
    CompiledOctree& out = *outp;

    // 1. Collecter TOUS les nœuds de l'arbre via un parcours en largeur (BFS)
    // pour garantir un ordre déterministe et attribuer des IDs contigus.
    std::vector<const OctreeNode*> allNodes;
    std::queue<const OctreeNode*> queue;
    queue.push(tree.root());

    while (!queue.empty()) {
        const OctreeNode* node = queue.front();
        queue.pop();
        if (!node) continue;

        allNodes.push_back(node);

        // Si ce n'est pas une feuille terminale, on planifie ses enfants
        if (!node->terminal()) {
            for (auto& child : node->children) {
                if (child) {
                    queue.push(child.get());
                }
            }
        }
    }

    // Réserver l'espace pour stocker l'intégralité de l'arbre de manière contiguë
    out.nodes_.resize(allNodes.size());

    // Table de correspondance pour retrouver instantanément l'ID (index) d'un nœud d'origine
    std::unordered_map<const OctreeNode*, NodeId> nodeToIndex;
    nodeToIndex.reserve(allNodes.size());
    for (std::size_t i = 0; i < allNodes.size(); ++i) {
        nodeToIndex[allNodes[i]] = static_cast<NodeId>(i);
    }

    // 2. Remplir les structures CompiledNode et lier les relations Parents -> Enfants
    for (std::size_t i = 0; i < allNodes.size(); ++i) {
        const OctreeNode* src = allNodes[i];
        CompiledNode& dst = out.nodes_[i];

        dst.bounds = src->bounds;
        dst.occupied = src->occupied;        
        dst.boundpointsind = src->boundpointsind;
        dst.boundpointsvert = src->boundpointsvert;
            dst.boundlodcount=src->boundlodcount;
        // Initialisation par défaut des voisins et enfants
        for (std::size_t f = 0; f < 6; ++f) {
            dst.neighborBegin[f] = 0;
            dst.neighborCount[f] = 0;
        }

        if (src->terminal()) {
            // C'est une feuille : pas d'enfants
            for (auto& child : dst.children) child = InvalidNode;
        } else {
            // C'est un nœud interne : on mappe les indices de ses enfants compilés
            for (std::size_t c = 0; c < 8; ++c) {
                if (src->children[c]) {
                    dst.children[c] = nodeToIndex[src->children[c].get()];
                } else {
                    dst.children[c] = InvalidNode;
                }
            }
        }
    }

    // 3. Précalculer la table de contiguïté des voisins (Uniquement pour les feuilles)
    std::vector<std::vector<NodeId>> faceNeighbors(allNodes.size() * 6);
    std::size_t totalNeighbors = 0;

    for (std::size_t i = 0; i < allNodes.size(); ++i) {
        const OctreeNode* leaf = allNodes[i];

        // On ne cherche les voisins géométriques que pour les feuilles terminaux
        if (!leaf->terminal()) continue;

        for (std::size_t f = 0; f < faces.size(); ++f) {
            std::vector<const OctreeNode*> neighbors;
            leaf->getNeighbors(faces[f].first, faces[f].second, neighbors);

            for (const OctreeNode* neighbor : neighbors) {
                if (!neighbor) continue;

                auto it = nodeToIndex.find(neighbor);
                if (it == nodeToIndex.end()) continue;

                faceNeighbors[i * 6 + f].push_back(it->second);
                totalNeighbors++;
            }
        }
    }

    // 4. Aplatir le stockage des voisins dans le vecteur global unique
    out.neighborStorage_.reserve(totalNeighbors);
    for (std::size_t i = 0; i < allNodes.size(); ++i) {
        if (!allNodes[i]->terminal()) continue; // Ignorer les nœuds internes

        for (std::size_t f = 0; f < 6; ++f) {
            std::size_t index = i * 6 + f;
            out.nodes_[i].neighborBegin[f] = static_cast<std::uint32_t>(out.neighborStorage_.size());
            out.nodes_[i].neighborCount[f] = static_cast<std::uint16_t>(faceNeighbors[index].size());

            out.neighborStorage_.insert(out.neighborStorage_.end(),
                                        faceNeighbors[index].begin(),
                                        faceNeighbors[index].end());
        }
    }

    return outp;
}

inline CompiledOctree * OcclusionOctree::compile() const {
    return CompiledOctree::build(*this);
}

class CompiledOctreeSerializer {
private:
    static constexpr std::uint32_t MagicHeader = 0x3854434F; // "OCT8" in ASCII
    static constexpr std::uint32_t FormatVersion = 1;

public:
    // Writes the octree to a binary file
    static bool saveToFile(const CompiledOctree& octree, const std::string& filepath);

    // Loads the octree from a binary file into an existing instance
    // Note: Requires modifying CompiledOctree or adding a friendship to allow data population.
    static bool loadFromFile(CompiledOctree& octree, const std::string& filepath) ;
};
class CompiledGraphSerializer {
private:
    static constexpr std::uint32_t MagicHeader =  0x41524850; // "PGRA" in ASCII;
    static constexpr std::uint32_t FormatVersion = 1;

public:
    // Writes the octree to a binary file
    static bool saveToFile(const CompiledGraph&graph, const std::string& filepath);

    // Loads the octree from a binary file into an existing instance
    // Note: Requires modifying CompiledOctree or adding a friendship to allow data population.
    static bool loadFromFile(CompiledGraph&graph, const std::string& filepath) ;
};

} // namespace openu
