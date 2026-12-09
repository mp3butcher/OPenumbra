
#include "openu/Octree.hpp"
#include <functional>
#include <assert.h>
#include <set>
#include <hash_map>
#include <fstream>
#include <iostream>
#include <meshoptimizer.h>
using namespace openu;


template <>
struct std::hash<BoxI> {
    size_t operator()(const BoxI& b) const {
        return static_cast<size_t>(b.id);
    }
};
// Vertex deduplication key (bit-exact)
struct Key { std::uint32_t x, y, z; bool operator==(Key const& o) const noexcept { return x==o.x && y==o.y && z==o.z; } };
struct KeyHash { std::size_t operator()(Key const& k) const noexcept {
        // cheap mix
        return (static_cast<std::size_t>(k.x) * 1664525u) ^ (static_cast<std::size_t>(k.y) * 22695477u) ^ (static_cast<std::size_t>(k.z) >> 1);
    }
};

struct BoxCandidate: public BoxI{
std::set<OctreeNode*> faggocited;
};

// Valeur représentant l'infini pour initialiser l'espace libre
constexpr int INF = 1e9;

struct VoxelGrid3D {
    int width;
    int height;
    int depth;
    std::vector<int> data;

    VoxelGrid3D(int w, int h, int d, int init_val = 0)
        : width(w), height(h), depth(d), data(w * h * d, init_val) {}

    // Accesseur direct pour les coordonnées (x, y, z)
    inline int& at(int x, int y, int z) {
        return data[z * (width * height) + y * width + x];
    }

    inline const int& at(int x, int y, int z) const {
        return data[z * (width * height) + y * width + x];
    }
    inline bool isValid(int x, int y, int z) const {
        return (x >= 0 && x < width && y >= 0 && y < height && z >= 0 && z < depth);
    }
};

/**
 * 3D Manhattan distance field from solid.
 * @param grid <0  : solid else free
 * @param dist : Manhattan SDF of grid.(must be initialized with 0 dist on solid and INF elsewhere)
 */
void computeManhattanDistanceField(VoxelGrid3D&dist) {
    // VoxelGrid3D dist(width, height, depth, INF);int *grid,int width,int height,int depth,
int width=dist.width, height=dist.height, depth=dist.depth;
    // // Étape 1 : Initialisation
    // for (int z = 0; z < depth; ++z) {
    //     for (int y = 0; y < height; ++y) {
    //         for (int x = 0; x < width; ++x) {
    //             if (grid[x+y*height+ z*width*height]<0) {//solid
    //                 dist.at(x, y, z) = 0; // La distance à soi-même est de 0 pour le solide
    //             }
    //         }
    //     }
    // }

    // Étape 2 : Passe Avant (Forward Pass) -> du haut/gauche/avant vers le bas/droite/arrière
    for (int z = 0; z < depth; ++z) {
        for (int y = 0; y < height; ++y) {
            for (int x = 0; x < width; ++x) {
                int d = dist.at(x, y, z);
                if (x > 0)       d = std::min(d, dist.at(x - 1, y, z) + 1);
                if (y > 0)       d = std::min(d, dist.at(x, y - 1, z) + 1);
                if (z > 0)       d = std::min(d, dist.at(x, y, z - 1) + 1);
                dist.at(x, y, z) = d;
            }
        }
    }

    // Étape 3 : Passe Arrière (Backward Pass) -> du bas/droite/arrière vers le haut/gauche/avant
    for (int z = depth - 1; z >= 0; --z) {
        for (int y = height - 1; y >= 0; --y) {
            for (int x = width - 1; x >= 0; --x) {
                int d = dist.at(x, y, z);

                if (x < width - 1)  d = std::min(d, dist.at(x + 1, y, z) + 1);
                if (y < height - 1) d = std::min(d, dist.at(x, y + 1, z) + 1);
                if (z < depth - 1)  d = std::min(d, dist.at(x, y, z + 1) + 1);

                dist.at(x, y, z) = d;
            }
        }
    }

}

// Structure légère pour stocker les coordonnées d'un voxel
struct Point3D {
    int x, y, z;
};



constexpr int32_t UNLABELED = 0;
struct CompressedAABB
{
 ushort xMin, yMin, zMin;
 ushort xMax, yMax, zMax;
};

//Bounding boxes quantization
 static CompressedAABB Compress(const AABB& objectBounds,const AABB& cellBounds)
{
    CompressedAABB compressed;
    float cellx = cellBounds.max.x - cellBounds.min.x;
    float celly = cellBounds.max.y - cellBounds.min.y;
    float cellz = cellBounds.max.z - cellBounds.min.z;

    //ratio (0.0 to 1.0)
    float rxMin = (objectBounds.min.x - cellBounds.min.x) / cellx;
    float ryMin = (objectBounds.min.y - cellBounds.min.y) / celly;
    float rzMin = (objectBounds.min.z - cellBounds.min.z) / cellz;

    float rxMax = (objectBounds.max.x - cellBounds.min.x) / cellx;
    float ryMax = (objectBounds.max.y - cellBounds.min.y) / celly;
    float rzMax = (objectBounds.max.z - cellBounds.min.z) / cellz;

    //clamped 16 bits quantization
    compressed.xMin =  std::clamp<ushort>(std::round(rxMin * 65535.f), 0, 65535);
    compressed.yMin =  std::clamp<ushort>(std::round(ryMin * 65535.f), 0, 65535);
    compressed.zMin =  std::clamp<ushort>(std::round(rzMin * 65535.f), 0, 65535);

    compressed.xMax =  std::clamp<ushort>(std::round(rxMax * 65535.f), 0, 65535);
    compressed.yMax =  std::clamp<ushort>(std::round(ryMax * 65535.f), 0, 65535);
    compressed.zMax =  std::clamp<ushort>(std::round(rzMax * 65535.f), 0, 65535);

    return compressed;
}

 static AABB Decompress(const CompressedAABB& compressed,const AABB &cellBounds)
{
    Vec3 min, max;
    float cellx = cellBounds.max.x - cellBounds.min.x;
    float celly = cellBounds.max.y - cellBounds.min.y;
    float cellz = cellBounds.max.z - cellBounds.min.z;
    //16 bit integer to float
    min.x = cellBounds.min.x + ((float)compressed.xMin / 65535.f) *  cellx;
    min.y = cellBounds.min.y + ((float)compressed.yMin / 65535.f) *  celly;
    min.z = cellBounds.min.z + ((float)compressed.zMin / 65535.f) *  cellz;

    max.x = cellBounds.min.x + ((float)compressed.xMax / 65535.f) *  cellx;
    max.y = cellBounds.min.y + ((float)compressed.yMax / 65535.f) *  celly;
    max.z = cellBounds.min.z + ((float)compressed.zMax / 65535.f) *  cellz;

    AABB decompressed;
    decompressed.min=min;
    decompressed.max=max;
    return decompressed;
}
// void  optimizemesh(std::vector<uint>& indices,uint beginindex, uint endindex, std::vector<Vec3> &vertices  ){
//     size_t target_index_count =   4; // Aim to an illusive square
//     float target_error = 0.005f;                    // Low error keeps curves intact
//     unsigned int options = meshopt_SimplifyLockBorder; // Prevents cracks on chunk edges!

//     std::vector<unsigned int> simplified_indices(endindex-beginindex);
//     std::vector<Vec3> simplified_vertices(vertices.size());
//     float result_error = 0.0f;

//     size_t new_index_count = meshopt_simplify(
//         simplified_indices.data(),
//         &indices[beginindex], endindex-beginindex,
//         &vertices[0].x, vertices.size(), sizeof(Vec3),
//         target_index_count, target_error, options, &result_error
//         );
//     simplified_indices.resize(new_index_count);
//     meshopt_optimizeVertexCache(
//         simplified_indices.data(),
//         simplified_indices.data(),
//         simplified_indices.size(),
//         vertices.size()
//         );

//     // Compact and reorder the vertex buffer in-place, and remap indices
//     size_t active_vertex_count = meshopt_optimizeVertexFetch(
//         simplified_vertices.data(),           // destination vertex buffer (can be same as source for in-place)
//         simplified_indices.data(), // index buffer (updated in-place to match new vertex order)
//         simplified_indices.size(), // number of indices
//         po->portalGeometryVertices.data(),           // source vertex buffer
//         po->portalGeometryVertices.size(),           // current total vertex count
//         sizeof(Vec3)             // byte stride of a single vertex
//         );

//     // 3. Shrink the vertex vector to discard collapsed/unused vertices
//     simplified_vertices.resize(active_vertex_count);
//     po->portalGeometryVertices=simplified_vertices;
//     po->portalGeometryIndices=simplified_indices;
// }
// Precomputed CCW cube indices by faces (12 triangles, 36 indices)
// Groups are: (X-,X+,Y-,Y+,Z-,Z+)
static const unsigned boxIndices[] = {
    0,4,2, 2,4,6,    // X-
    1,3,5, 3,7,5,    // X+
    0,1,4, 1,5,4,    // Y-
    2,6,3, 3,6,7,    // Y+
    0,2,1, 1,2,3,    // Z-
    4,5,6, 5,7,6     // Z+
};
void OctreeNode::generateOptimizedGraph(GraphNode*graph, uint8_t maxDepth)
{
    std::vector<OctreeNode*>  leaves;
    std::vector<OctreeNode*>  bigleaves;
    std::unordered_map<GraphNode*, OctreeNode*> graphtooct;
    std::unordered_map<OctreeNode*, GraphNode*> oct2graph;
    GraphNode *graphr=graph;
    uint8_t minDepth=100;

    uint dims=1<<(maxDepth);
    //voxels representation of Octree
    struct Boxfield{
        int boxid{0};
        OctreeNode*node{nullptr};
    };
    VoxelGrid3D distancefield(dims,dims,dims,INF), labels(dims,dims,dims,UNLABELED);


    std::vector<Boxfield> voxels;
    int oqpcount=0;
    voxels.resize(dims*dims*dims);

    //recursive getintersecting AABB
    auto getIntersecting=[](auto &&self,const AABB &bounds, const OctreeNode&node,std::vector<const OctreeNode*>&intersecting){

        if(node.terminal())
        {
            intersecting.push_back(&node);

            return;
        }
        for(auto &c : node.children)
            if(c->bounds.intersects(bounds))//note that intersect is to
                self(self,bounds,c,intersecting);

    };

    std::unordered_map<OctreeNode*,BoxI> nodeIntCache;
    auto getXYZ=[&](OctreeNode*node,uint&xmin,uint&ymin,uint&zmin,uint&xmax,uint&ymax,uint&zmax)->void{

        // auto cached=nodeIntCache[node];
        // if(cached.x_min != std::numeric_limits<uint>::max())
        // {
        //     xmin = cached.x_min;
        //     ymin = cached.y_min;
        //     zmin= cached.z_min;
        //     xmax = cached.x_max;
        //     ymax = cached.y_max;
        //     zmax = cached.z_max;
        //     return;
        // }

        std::vector<char> path;
        OctreeNode *parent=node;
        while(parent){path.push_back(parent->localMorton); parent=parent->parent;}

        std::reverse(path.begin(), path.end());
        xmin=0; ymin=0; zmin=0;
        int d=maxDepth;
        for (auto p : path) {
            xmin += (p & 1) << d;
            ymin += ((p & 2) >> 1) << d; // Ramène le bit 1 à la position 0, puis décale de d
            zmin += ((p & 4) >> 2) << d; // Ramène le bit 2 à la position 0, puis décale de d
            --d;
        }
        uint size = 1 << (d + 1);

        // Bornes incluses (ex: si xmin=0 et size=4, xmax=3)
        xmax = xmin + size - 1;
        ymax = ymin + size - 1;
        zmax = zmin + size - 1;

        BoxI cached;
        cached.x_min=xmin;        cached.y_min=ymin;        cached.z_min=zmin;
        cached.x_max=xmax;        cached.y_max=ymax;        cached.z_max=zmax;
        node->ibox=cached;
        //nodeIntCache[node]=cached;

    };
    auto getAABBFromXYZ = [&](uint xmin, uint ymin, uint zmin, uint xmax, uint ymax, uint zmax, const AABB& rootBounds) -> AABB {
        uint size = xmax - xmin + 1;
        int dd = 0;

        // Détermine la profondeur actuelle du nœud par rapport à maxDepth
        uint tempSize = size;
        while (tempSize > 1) {
            dd++;
            tempSize >>= 1;
        }
        int nodeDepth = maxDepth - dd;

        // Reconstruction du chemin du nœud actuel vers la racine
        std::vector<int> path;
        std::vector<int> pathmax;
        path.reserve(nodeDepth);

        uint _xmin = xmin >> (maxDepth - nodeDepth);
        uint _ymin = ymin >> (maxDepth - nodeDepth);
        uint _zmin = zmin >> (maxDepth - nodeDepth);

        uint _xmax = (xmax+1) >> (maxDepth - nodeDepth);
        uint _ymax = (ymax+1) >> (maxDepth - nodeDepth);
        uint _zmax = (zmax+1) >> (maxDepth - nodeDepth);

        for (int i = 0; i < nodeDepth; ++i) {
            int x = _xmin & 1;
            int y = _ymin & 1;
            int z = _zmin & 1;

            int childid = x | (y << 1) | (z << 2);
            path.push_back(childid);

            _xmin >>= 1;
            _ymin >>= 1;
            _zmin >>= 1;
        }

        std::reverse(path.begin(), path.end());

        // Calcul des coordonnées spatiales réelles de l'AABB
        AABB ret;
        ret.min = rootBounds.min;
        ret.max = rootBounds.max;

        for (auto p : path) {
            Vec3 center=(ret.max+ret.min)*0.5;
            if (p & 1) ret.min.x = center.x; else ret.max.x = center.x;
            if (p & 2) ret.min.y = center.y; else ret.max.y = center.y;
            if (p & 4) ret.min.z = center.z; else ret.max.z = center.z;
        }
        return ret;
    };
    struct
        TryResult
    {
        float score = std::numeric_limits<float>::max();
       // std::set<OctreeNode* > faggocitedcandidates;
        BoxI extension;
    };
    //try_expand_face arguments per face
    int fs[6][6] {
        {-1,  0,  0,  0,  0,  0},// Face -X
        {0,  0,  0,  1,  0,  0},// Face +X
        { 0, -1,  0,  0,  0,  0},// Face -Y
        { 0,  0,  0,  0,  1,  0},// Face +Y
        { 0,  0, -1,  0,  0,  0}, // Face -Z
        { 0,  0,  0,  0,  0,  1}// Face +Z
    };

    //checkBox neigborhood and count number of free path voxel
    auto  evaluateNeighboorhood=[&](const BoxI& box)->unsigned int
    {
        unsigned int cptfree = 0;
        int test_x_min = box.x_min -1;if(test_x_min<0) test_x_min=0;//return std::numeric_limits<int>::max();
        int test_x_max = box.x_max +1; if(test_x_max>=dims) test_x_max=dims-1; //return std::numeric_limits<int>::max();
        int test_y_min = box.y_min -1;if(test_y_min<0) test_y_min=0;// return std::numeric_limits<int>::max();
        int test_y_max = box.y_max +1;if(test_y_max>=dims) test_y_max=dims-1; // return std::numeric_limits<int>::max();
        int test_z_min = box.z_min -1;if(test_z_min<0) test_z_min=0;// return std::numeric_limits<int>::max();
        int test_z_max = box.z_max +1;if(test_z_max>=dims)  test_z_max=dims-1; //return std::numeric_limits<int>::max();

        auto checkvox=[&](const Boxfield& v)->void
        {
            if( !v.node->occupied )
                cptfree++;
        };
        for (int z = box.z_min; z <= box.z_max; ++z) {
            for (int y = box.y_min; y <= box.y_max; ++y) {
                checkvox(voxels[test_x_min +dims*y + dims*dims* z]);
                checkvox(voxels[test_x_max +dims*y + dims*dims* z]);
            }
        }
        for (int z = box.z_min; z <= box.z_max; ++z) {
            for (int x = box.x_min; x <= box.x_max; ++x) {
                checkvox(voxels[x+dims*(test_y_min) + dims*dims* z]);
                checkvox(voxels[x+dims*(test_y_max) + dims*dims* z]);
            }
        }
        for (int y = box.y_min; y <= box.y_max; ++y) {
            for (int x = box.x_min; x <= box.x_max; ++x) {
                checkvox(voxels[x+dims*y + dims*dims* (test_z_min)]);
                checkvox(voxels[x+dims*y + dims*dims* (test_z_max)]);
            }
        }
        return cptfree;
    };


    auto constructbasegraph = [&](auto&& self, OctreeNode* node,GraphNode *graphptr) -> void {
        if (!node) return;

        if (!node->terminal()) {
            uint8_t i=0;
            for (const auto& c : node->children)
            {
              //  graphptr->children.emplace_back(std::unique_ptr<GraphNode>(new GraphNode(graphptr)));
                self(self,c.get(),graphptr);//->children[i++].get());

            }
            return;
        }
        bool nodeoccupied=node->occupied;//|| !node->boundpointsind.empty();
        if(!nodeoccupied)    minDepth=std::min(minDepth, node->depth);
        // graphptr->occupied = node->occupied; //simple copy
        // graphptr->bounds = node->bounds; //simple copy
        // oct2graph[node]=graphptr;
        // graphtooct[graphptr]=node;
        leaves.push_back(node);
        //if(node->occupied)
        {
            int oqp =nodeoccupied?-1:0;
            //generate ibounds once and store it in octree terminal nodes
            uint xmin,xmax,ymin,ymax,zmin,zmax;
            getXYZ(node,xmin,ymin,zmin,xmax,ymax,zmax);
           auto test=getAABBFromXYZ(xmin,ymin,zmin,xmax,ymax,zmax,this->bounds);


             assert(test.max==node->bounds.max);
              assert(test.min==node->bounds.min);
            assert(node->ibox.get_volume()==1<<(3*(maxDepth-node->depth)));
            for (int z = zmin; z <= zmax; ++z) {
                for (int y = ymin; y <= ymax; ++y) {
                    for (int x = xmin; x <= xmax; ++x) {
                        assert(x+dims*y+dims*dims*z<dims*dims*dims);
                        assert(voxels[x+dims*y+dims*dims*z].boxid ==0);
                        voxels[x+dims*y+dims*dims*z].node = node;
                        voxels[x+dims*y+dims*dims*z].boxid =  oqp;
                        if(nodeoccupied) distancefield.at(x,y,z)=0;///init distance field
                        else distancefield.at(x,y,z)=INF;
                    }
                }
            }
        }
    };
    constructbasegraph(constructbasegraph, this, graphr);

#define MAX_PORTAL_PER_GRAPHNODE 100
    /// portal vertices cache
    std::unordered_map<Key, std::uint32_t, KeyHash> vertMap[MAX_PORTAL_PER_GRAPHNODE];
    for(auto &vi:vertMap)vi.reserve(4096);
    std::vector<Vec3> portalspointsvert[MAX_PORTAL_PER_GRAPHNODE];
    std::vector <uint> portalspointsindices[MAX_PORTAL_PER_GRAPHNODE];
    auto addVertex = [&](const Vec3& v, int portalid) -> std::uint32_t {
        Key k;
        static_assert(sizeof(float) == sizeof(std::uint32_t), "requires 32-bit float");
        memcpy(&k.x, &v.x, sizeof(float));
        memcpy(&k.y, &v.y, sizeof(float));
        memcpy(&k.z, &v.z, sizeof(float));
        auto it = vertMap[portalid].find(k);
        if (it != vertMap[portalid].end()) return it->second;
        std::uint32_t idx = static_cast<std::uint32_t>(portalspointsvert[portalid].size());
        portalspointsvert[portalid].push_back(v);
        vertMap[portalid].emplace(k, idx);
        return idx;
    };
    /**
     * Watershed algorithm optimised for Manhattan distance fieldin O(N) via Bucket Sort (discrete sweep from MaxDist to 1)
     * detect seed on the fly if neighbirs have no labels
     * @return lastlabel used
     */
    auto computeLinearWatershed3D =[&](const VoxelGrid3D& sdf,VoxelGrid3D& labels) ->int {
        int w = sdf.width;
        int h = sdf.height;
        int d = sdf.depth;

        //seek maximum distance of the sdf
        int32_t max_dist = 0;
        for (int32_t val : sdf.data) {
            if (val > max_dist) max_dist = val;
        }
        if(max_dist==INF)
            std::cerr<<"invalid sdf: no solid cell at this resolution: increase octree depth"<<std::endl;

        // SDF Bucket Sort
        std::vector<std::vector<Point3D>> buckets(max_dist + 1);
        for (int z = 0; z < d; ++z) {
            for (int y = 0; y < h; ++y) {
                for (int x = 0; x < w; ++x) {
                    int32_t dist = sdf.at(x, y, z);
                    if (dist >= 0) { // ignore solid cell (dist == 0)
                        buckets[dist].push_back({x, y, z});
                    }
                }
            }
        }

        //same face ordering as fs
        const int dx[] = {-1, 1, 0, 0, 0, 0};
        const int dy[] = {0, 0, -1, 1, 0, 0};
        const int dz[] = {0, 0, 0, 0, -1, 1};

        int32_t next_label = 1;

        //floodfill from maxdist to 0
        for (int32_t current_dist = max_dist; current_dist >= 1; --current_dist) {
            const auto& current_bucket = buckets[current_dist];

            ///temporary points to propagate labels inside of a same bucket if necessary
            //and find labels junction to insert portal
            std::vector<Point3D> propagation_queue;

            for (const auto& pt : current_bucket) {
                if (labels.at(pt.x, pt.y, pt.z) != UNLABELED) continue;

                int32_t neighbor_label = UNLABELED;

                // seek neighbors (at equal or greater distance) for an existing label
                for (int i = 0; i < 6; ++i) {
                    int nx = pt.x + dx[i];
                    int ny = pt.y + dy[i];
                    int nz = pt.z + dz[i];

                    if (labels.isValid(nx, ny, nz)) {
                        int32_t l = labels.at(nx, ny, nz);
                        if (l > UNLABELED) {
                            neighbor_label = l;
                            break; // find existing label to attach to
                        }
                    }
                }

                if (neighbor_label > UNLABELED) {
                    labels.at(pt.x, pt.y, pt.z) = neighbor_label;
                    auto & v=voxels[pt.x+pt.y*dims+pt.z*dims*dims];
                    graph->children[neighbor_label-1]->bounds.expandBy(v.node->bounds);
                    graph->children[neighbor_label-1]->octNodes.insert(v.node);
                } else {
                    // new local max : create a new label
                    GraphNode * newgraphnode=new GraphNode(graph);
                    newgraphnode->label=next_label;
                    auto & v=voxels[pt.x+pt.y*dims+pt.z*dims*dims];
                    newgraphnode->bounds.expandBy(v.node->bounds);
                    newgraphnode->octNodes.insert(v.node);
                    graph->children.emplace_back(newgraphnode);
                    labels.at(pt.x, pt.y, pt.z) = next_label++;
                    propagation_queue.push_back(pt);
                }
                if(current_dist==1)
                {auto current_label=labels.at(pt.x, pt.y, pt.z);
                    ///populate solid nodes with solid neigbors
                    for (int f = 0; f < 6; ++f) {
                        int nx = pt.x + dx[f];
                        int ny = pt.y + dy[f];
                        int nz = pt.z + dz[f];

                        if (labels.isValid(nx, ny, nz) ){
                            auto vox=voxels[nx+ny*dims+nz*dims*dims];
                            if(vox.boxid<0)
                            {
                                auto n=vox.node;
                                //  while(n->depth>maxDepth-3) n=n->parent;
                                graph->children[current_label-1]->bounds.expandBy(n->bounds);
                                graph->children[current_label-1]->octNodes.insert(n);
                            }
                        }
                    }

                }
            }

            // local propagation step (BFS) to manage "plates" with same max distance
            size_t head = 0;
            while (head < propagation_queue.size()) {
                Point3D pt = propagation_queue[head++];
                int32_t current_label = labels.at(pt.x, pt.y, pt.z);

                for (int f = 0; f < 6; ++f) {
                    int nx = pt.x + dx[f];
                    int ny = pt.y + dy[f];
                    int nz = pt.z + dz[f];

                    if (labels.isValid(nx, ny, nz) )
                    {
                        auto nxyz =labels.at(nx, ny, nz);
                        if( sdf.at(nx, ny, nz) == current_dist) {

                            if (nxyz == UNLABELED) {
                                labels.at(nx, ny, nz) = current_label;
                                auto & v=voxels[nx+ny*dims+nz*dims*dims];
                                graph->children[current_label-1]->bounds.expandBy(v.node->bounds);
                                graph->children[current_label-1]->octNodes.insert(v.node);
                                propagation_queue.push_back({nx, ny, nz});
                            }
                        }
                    }
                }
            }
        }

        //find portals
        for (int z = 0; z < d; ++z) {
            for (int y = 0; y < h; ++y) {
                for (int x = 0; x < w; ++x) {
                    Point3D pt{x,y,z};
                    int32_t current_label = labels.at(x, y, z);
                    if(current_label==UNLABELED) continue;
                    for (int f = 0; f < 6; ++f) {
                        int nx = pt.x + dx[f];
                        int ny = pt.y + dy[f];
                        int nz = pt.z + dz[f];

                        if (labels.isValid(nx, ny, nz)) {
                            auto &v = voxels[nx + ny * dims + nz * dims * dims];
                            graph->children[current_label - 1]->bounds.expandBy(v.node->bounds);
                            graph->children[current_label - 1]->octNodes.insert(v.node);
                        }
                    }
                    // only inspect positive directions. prevents portal face boundary from being emitted twice.
                    for (int f = 1; f < 6; f += 2) {
                                int nx = pt.x + dx[f];
                                int ny = pt.y + dy[f];
                                int nz = pt.z + dz[f];

                                if (labels.isValid(nx, ny, nz) )
                                {
                                    auto nxyz =labels.at(nx, ny, nz);
                                        //else potential portal
                                    if (nxyz != UNLABELED) {
                                        if(nxyz!=current_label){

                                            Portal * foundportal=nullptr;
                                            for(auto l:graph->children[current_label-1]->links) if((l->links[0]->label==nxyz &&l->links[1]->label==current_label)
                                                    || (l->links[1]->label==nxyz &&l->links[0]->label==current_label) )
                                                {foundportal=l; break;}

                                            if(!foundportal)
                                            {
                                                foundportal=new Portal();
                                                foundportal->links[0]= graph->children[current_label-1].get();
                                                foundportal->links[1]= graph->children[nxyz-1].get();
                                                graph->children[current_label-1]->links.push_back(foundportal);
                                             //   if(!graph->children[nxyz-1])graph->children[nxyz-1]= std::unique_ptr<GraphNode>(new GraphNode(graph));
                                                graph->children[nxyz-1]->links.push_back(foundportal);
                                            }

                                            //add vertices
                                            auto b = getAABBFromXYZ(pt.x, pt.y, pt.z,pt.x, pt.y, pt.z,this->bounds);
                                            Vec3 vCorner[8];
                                            vCorner[0] = {b.min.x, b.min.y, b.min.z};
                                            vCorner[1] = {b.max.x, b.min.y, b.min.z};
                                            vCorner[2] = {b.min.x, b.max.y, b.min.z};
                                            vCorner[3] = {b.max.x, b.max.y, b.min.z};
                                            vCorner[4] = {b.min.x, b.min.y, b.max.z};
                                            vCorner[5] = {b.max.x, b.min.y, b.max.z};
                                            vCorner[6] = {b.min.x, b.max.y, b.max.z};
                                            vCorner[7] = {b.max.x, b.max.y, b.max.z};
                                            const unsigned* triIdx = boxIndices + (f * 6);
                                            for (int t = 0; t < 6; ++t) {
                                                unsigned cornerIdx = triIdx[t];
                                                Vec3 const& corner = vCorner[cornerIdx];
                                                //not dindexed triangles..have to postprocess
                                                foundportal->portalGeometryIndices.push_back(foundportal->portalGeometryVertices.size());
                                                foundportal->portalGeometryVertices.push_back(corner);
                                            }
                                        }
                                    }

                                }
                            }
                }
            }
        }
        return next_label-1;
    };
    //classified space in not convex rooms (but portals minimized)
    // later we map this space we the octree
    computeManhattanDistanceField(distancefield);
   int maxlabel= computeLinearWatershed3D(distancefield,labels);
    maxlabel++;
//postprocess graph
    std::unordered_set<Portal*> processedPortals;
    auto ocnodesize=(this->bounds.max.x-this->bounds.min.x)/(float)dims;
    for(auto &gn:graph->children)
    {
        //index portal geometry
        for(auto& po:gn->links)
        {
                if (!processedPortals.insert(po).second) continue;

            std::vector<Vec3> tempvertice= po->portalGeometryVertices;
            po->portalGeometryIndices.clear();
            po->portalGeometryVertices.clear();
            portalspointsvert[0].clear();
            vertMap[0].clear();
            for (auto &v : tempvertice) {
                po->bounds.expandBy(v);
                std::uint32_t vid = addVertex(v, 0);
                portalspointsindices[0].push_back(static_cast<uint>(vid));
            }
            po->portalGeometryVertices=portalspointsvert[0];
            po->portalGeometryIndices=portalspointsindices[0];
            portalspointsindices[0].clear();
            portalspointsvert[0].clear();
            vertMap[0].clear();

            //optimize portal mesh
            // size_t target_index_count =   4; // Aim to an illusive square
            // float target_error = 0.005f;                    // Low error keeps curves intact
            // unsigned int options = meshopt_SimplifyLockBorder; // Prevents cracks on chunk edges!


            // std::vector<unsigned int> simplified_indices(po->portalGeometryIndices.size());
            // std::vector<Vec3> simplified_vertices(po->portalGeometryVertices.size());
            // float result_error = 0.0f;

            // size_t new_index_count = meshopt_simplify(
            //     simplified_indices.data(),
            //     po->portalGeometryIndices.data(), po->portalGeometryIndices.size(),
            //     &po->portalGeometryVertices[0].x, po->portalGeometryVertices.size(), sizeof(Vec3),
            //     target_index_count, target_error, options, &result_error
            //     );
            // simplified_indices.resize(new_index_count);
            // meshopt_optimizeVertexCache(
            //     simplified_indices.data(),
            //     simplified_indices.data(),
            //     simplified_indices.size(),
            //     po->portalGeometryVertices.size()
            //     );

            // // 2. Compact and reorder the vertex buffer in-place, and remap indices
            // size_t active_vertex_count = meshopt_optimizeVertexFetch(
            //     simplified_vertices.data(),           // destination vertex buffer (can be same as source for in-place)
            //     simplified_indices.data(), // index buffer (updated in-place to match new vertex order)
            //     simplified_indices.size(), // number of indices
            //     po->portalGeometryVertices.data(),           // source vertex buffer
            //     po->portalGeometryVertices.size(),           // current total vertex count
            //     sizeof(Vec3)             // byte stride of a single vertex
            //     );

            // // 3. Shrink the vertex vector to discard collapsed/unused vertices
            // simplified_vertices.resize(active_vertex_count);
            // po->portalGeometryVertices=simplified_vertices;
            // po->portalGeometryIndices=simplified_indices;
        }
        //grid inner cell over graph node bouns
        {
            auto gnodesize=gn->bounds.max-gn->bounds.min;
            gnodesize.x=std::round(gnodesize.x/ocnodesize);
            gnodesize.y=std::round(gnodesize.y/ocnodesize);
            gnodesize.z=std::round(gnodesize.z/ocnodesize);
            gn->griddims[0]=gnodesize.x;gn->griddims[1]=gnodesize.y;gn->griddims[2]=gnodesize.z;
            gn->octGrid.resize(gn->griddims[0]*gn->griddims[1]*gn->griddims[2]);
            for(auto & og:gn->octGrid)og=nullptr;
            for(auto& oct:gn->octNodes)
            {
                //if(oct->boundpointsind.empty()) continue;//filter unoccupied
                //find index in grid
                int minnodeidx[3];int maxnodeidx[3];Vec3 ocoffset=oct->bounds.min-gn->bounds.min;
                minnodeidx[0]=std::round(ocoffset.x/ocnodesize);
                minnodeidx[1]=std::round(ocoffset.y/ocnodesize);
                minnodeidx[2]=std::round(ocoffset.z/ocnodesize);
                ocoffset=oct->bounds.max-gn->bounds.min;
                maxnodeidx[0]=std::round(ocoffset.x/ocnodesize);
                maxnodeidx[1]=std::round(ocoffset.y/ocnodesize);
                maxnodeidx[2]=std::round(ocoffset.z/ocnodesize);
                assert( maxnodeidx[0]<= gn->griddims[0] && maxnodeidx[2]<= gn->griddims[2] && maxnodeidx[1]<= gn->griddims[1]);
                for (int z =  minnodeidx[2]; z <  maxnodeidx[2]; ++z) {
                    for (int y =  minnodeidx[1]; y < maxnodeidx[1]; ++y) {
                        for (int x = minnodeidx[0]; x < maxnodeidx[0]; ++x) {
                            assert(x+ y*gn->griddims[0]  +z*gn->griddims[0]*gn->griddims[1] < gn->octGrid.size());
                gn->octGrid[x+ y*gn->griddims[0]  +z*gn->griddims[0]*gn->griddims[1]  ]=oct;
                        }}}
            }


        }
    }

    {    //stats results
        int portalcount = 0, maxportalcount = 0;
        for(auto &g:graph->children){
            assert(g->links.size()<MAX_PORTAL_PER_GRAPHNODE);
            if(maxportalcount<g->links.size())
                maxportalcount = g->links.size();
            portalcount+=g.get()->links.size();
        }
        std::cout<<"graph size: "<<graph->children.size()<<" / portalcount: "<<portalcount<<std::endl;
        std::cout<<"max connexity: "<<maxportalcount<<std::endl;
    }
    return;
    //classify leaves in Labels
    for(auto &l:leaves){
       if(l->occupied)continue;
        std::unordered_map<int,uint> labelcounts;
        for (int z =  l->ibox.z_min; z <=  l->ibox.z_max; ++z) {
            for (int y =  l->ibox.y_min; y <=  l->ibox.y_max; ++y) {
                for (int x =  l->ibox.x_min; x <=  l->ibox.x_max; ++x) {
                    auto c=labels.at(x,y,z);
                    if(c!=0)labelcounts[c]++;
                }}}
        std::unordered_map<int,uint>::const_iterator maxcount=labelcounts.begin();
        for(std::unordered_map<int,uint>::const_iterator lc=labelcounts.begin();lc!=labelcounts.end();++lc)
            if(lc->second>maxcount->second)maxcount=lc;
        //assign maxcount first label to leaf
        //set maxcount as dominant label
        for (int z =  l->ibox.z_min; z <=  l->ibox.z_max; ++z) {
            for (int y =  l->ibox.y_min; y <=  l->ibox.y_max; ++y) {
                for (int x =  l->ibox.x_min; x <=  l->ibox.x_max; ++x) {
                    labels.at(x,y,z)=maxcount->first;
                }}}
    }
    auto getocbylabel=[&](const int label,std::vector<OctreeNode*>&out)->void{
        for(auto &l:leaves){
            if(l->occupied)continue;
            if(labels.at(l->ibox.x_min,l->ibox.y_min,l->ibox.z_min)==label)
                out.push_back(l);
        }
    };


    int cptoqp=0;
    int cptfree=0;

    for(auto v:voxels)  {  if(v.boxid==-1){++cptoqp;assert(v.node->occupied);}else assert(!v.node->occupied);    assert(v.node);}

    //for(auto &l:leaves) if(!l->occupied) minDepth=std::min(minDepth,l->depth);
    for(auto &l:leaves) if(l->depth==minDepth && !l->occupied) bigleaves.push_back(l);


    struct CompareBox {
        bool operator()(const BoxI* a, const BoxI* b) const{
             if (a->get_volume() != b->get_volume()) {
                return a->get_volume() > b->get_volume();
            }
            return a->id < b->id;
        }
    };

    uint next_id=1;
  //  std::unordered_map< int, BoxI> // std::set<OctreeNode*>, std::hash<BoxI>,std::equal_to<BoxI>>

    //use 2 containers: 1 to get tinyiest box, 1 to find box by id
    //must be carefull to keep coherency in both
   struct BoxManager {
       std::set<BoxI*,CompareBox>
    pq,pqfreezed;
    std::unordered_map< int, std::unique_ptr<BoxI>> searchpq;
       void eraseById(int r){
           auto it=searchpq.find(r);
           assert(it!=searchpq.end());
           pq.erase((*it).second.get());
           searchpq.erase(it);
       }
       void insert(const BoxI&b){
           auto box = std::make_unique<BoxI>(BoxI{b.id,b.x_min,b.y_min,b.z_min,b.x_max,b.y_max,b.z_max});
           pq.insert(box.get());
           searchpq[b.id] = std::move(box);
       };
   };
   BoxManager boxes;

    std::set<int> tinycache;//cache to avoid Box expension reentrance
    std::set<OctreeNode*> octinycache;
    int currentlabel=0;
    // Tente d'étendre une face spécifique de la boîte d'une unité
    auto  try_expand_face=[&](const BoxI& box,TryResult &tr, int dx_min, int dy_min, int dz_min, int dx_max, int dy_max, int dz_max,const bool checklabel=true)->void {
        // Déterminer la zone de la "tranche" à tester
        tinycache.clear();
        octinycache.clear();

        tr.score=std::numeric_limits<float>::max();
        int test_x_min = box.x_min + dx_min ; if(test_x_min<0) return ;
        int test_x_max = box.x_max + dx_max ; if(test_x_max>=dims) return ;
        int test_y_min = box.y_min + dy_min ;if(test_y_min<0) return ;
        int test_y_max = box.y_max + dy_max ;if(test_y_max>=dims) return ;
        int test_z_min = box.z_min + dz_min ;if(test_z_min<0) return ;
        int test_z_max = box.z_max + dz_max ;if(test_z_max>=dims) return ;
        int cpt=0,cptsolid=0,cptfree=0;  ;
        // Étape 1: Vérifier si toute la tranche candidate est strictement LIBRE (STATE_FREE)
        BoxI b,alreadytested=box;
        b.x_min=test_x_min;b.y_min=test_y_min;b.z_min=test_z_min;
        b.x_max=test_x_max;b.y_max=test_y_max;b.z_max=test_z_max;
        tr.extension=b;
        while(tr.extension.get_volume()!=alreadytested.get_volume())
        {
            for (int z = tr.extension.z_min; z <=  tr.extension.z_max; ++z) {
                for (int y = tr.extension.y_min; y <= tr.extension.y_max; ++y) {
                    for (int x = tr.extension.x_min; x <=  tr.extension.x_max; ++x)
                        if(x<alreadytested.x_min||y<alreadytested.y_min||z<alreadytested.z_min||
                            x>alreadytested.x_max||y>alreadytested.y_max||z>alreadytested.z_max )
                        {

                            cpt++;
                            if(checklabel) if (labels.at(x,y,z)!=currentlabel) return;
                            auto & v=voxels[x+dims*y + dims*dims* z];
                            //analyse voxels to get an higher score
                            if(  v.boxid>=0)
                            {
                                if(v.boxid>0&&v.boxid!=box.id){
                                    tr.extension.id=v.boxid ;//exploit id to find boxi by id
                                    if(tinycache.find(v.boxid)==tinycache.end()){
                                        auto concurrent=boxes.searchpq.find( v.boxid);
                                        if(concurrent == boxes.searchpq.end()){
                                            // auto concurrent2=pqfreezed.find(v.boxid);
                                            // if(concurrent2 != pqfreezed.end()){
                                            //     //extend with whole concurrent extents
                                            //     b.expandBy(concurrent2->second);
                                            // }
                                        }else{
                                            b.expandBy(*concurrent->second.get());
                                        }
                                        tinycache.insert(v.boxid);
                                    }
                                }
                                if(v.boxid ==0 )
                                {
                                    if(octinycache.find(v.node)==octinycache.end()){
                                        b.expandBy(v.node->ibox);
                                        octinycache.insert(v.node);
                                    }

                                }
                            }
                            else { return ;}
                        }
                }
            }
            alreadytested= tr.extension;
            tr.extension=b;
        }
        //debug
        //   tr.extension.expandBy(box);
        //  tr.extension.x_min = std::min(tr.extension.x_min, box.x_min); tr.extension.y_min = std::min(tr.extension.y_min, box.y_min); tr.extension.z_min = std::min(tr.extension.z_min, box.z_min);
        //  tr.extension.x_max = std::max(tr.extension.x_max, box.x_max); tr.extension.y_max = std::max(tr.extension.y_max, box.y_max); tr.extension.z_max = std::max(tr.extension.z_max, box.z_max);
        assert(tr.extension.x_min<dims&&tr.extension.y_min<dims&&tr.extension.z_min<dims);
        assert(tr.extension.x_max<dims&&tr.extension.y_max<dims&&tr.extension.z_max<dims);
        //stat real octree node
        for (int zz = tr.extension.z_min; zz <=  tr.extension.z_max; ++zz) {
            for (int yy = tr.extension.y_min; yy <= tr.extension.y_max; ++yy) {
                for (int xx = tr.extension.x_min; xx <=  tr.extension.x_max; ++xx) {
                    auto & v2=voxels[xx+dims*yy + dims*dims* zz];
                    if(v2.boxid != box.id && v2.boxid>=0) // !v2.node->occupied )
                        cptfree++;
                    if (v2.boxid<0){//// Obstacle ou déjà pris par une autre boîte v2.boxid != box.id &&
                        cptsolid++;
                        return;
                    }
                }
            }
        }

        float ret=0;
        if(cptfree>0)ret+=((float)box.get_volume())/(float)cptfree;//
        else ret=std::numeric_limits<float>::max();
        // if(cptsolid>0) ret+= (1.0*(float)cptsolid);
        // else ret+=0000000.0;
        tr.score = ret;
        return ;//float(cptsolid)/(float)cpt;
    };

    int earlyexticount=(dims/2)*(dims/2)*(dims/2);
    float mincellvolume=(this->bounds.max.x-this->bounds.min.x)/(float)dims;
    mincellvolume*=mincellvolume*mincellvolume;
    auto  try_expand_face_minimize_portals=[&](const BoxI& box,TryResult &tr, int dx_min, int dy_min, int dz_min, int dx_max, int dy_max, int dz_max)->void {
        tinycache.clear();
        octinycache.clear();
        tr.score = std::numeric_limits<float>::max();
  // if(box.get_volume()>1024*10)return;
        //early exit 128
        //32->max connectivity 87
        //64->max connectivity 87
        //early exit 512
        //64->max connectivity 88

        int test_x_min = box.x_min + dx_min; if(test_x_min<0) return ;
        int test_x_max = box.x_max + dx_max; if(test_x_max>=dims) return ;
        int test_y_min = box.y_min + dy_min; if(test_y_min<0) return ;
        int test_y_max = box.y_max + dy_max; if(test_y_max>=dims) return ;
        int test_z_min = box.z_min + dz_min; if(test_z_min<0) return ;
        int test_z_max = box.z_max + dz_max; if(test_z_max>=dims) return ;

        int cpt=0,cptsolid=0,cptfree=0;  ;
        BoxI b,alreadytested=box;
        b.x_min=test_x_min;b.y_min=test_y_min;b.z_min=test_z_min;
        b.x_max=test_x_max;b.y_max=test_y_max;b.z_max=test_z_max;
        tr.extension=b;
        while(tr.extension.get_volume()!=alreadytested.get_volume())
        {
          if( tr.extension.get_volume()>=earlyexticount)return;
            for (int z = tr.extension.z_min; z <=  tr.extension.z_max; ++z) {
                for (int y = tr.extension.y_min; y <= tr.extension.y_max; ++y) {
                    for (int x = tr.extension.x_min; x <=  tr.extension.x_max; ++x)
                        if(x<alreadytested.x_min||y<alreadytested.y_min||z<alreadytested.z_min||
                            x>alreadytested.x_max||y>alreadytested.y_max||z>alreadytested.z_max )
                        {

                            auto & v=voxels[x+dims*y + dims*dims* z];
                  //          if (labels.at(x,y,z)!=currentlabel&&v.boxid>=0) return;
                            cpt++;
                            if( true)// v.boxid>=0)
                            {
                                if(v.boxid>0&&v.boxid!=box.id){
                                    tr.extension.id=v.boxid ;//exploit id to find boxi by id
                                    if(tinycache.find(v.boxid)==tinycache.end()){
                                        auto concurrent=boxes.searchpq.find( v.boxid);
                                        if(concurrent == boxes.searchpq.end()){
                                            // auto concurrent2=pqfreezed.find(v.boxid);
                                            // if(concurrent2 != pqfreezed.end()){
                                            //     //extend with whole concurrent extents
                                            //     b.expandBy(concurrent2->second);
                                            // }
                                        }else{
                                            b.expandBy(*concurrent->second);
                                        }
                                        tinycache.insert(v.boxid);
                                    }
                                }
                                if(v.boxid <=0 )
                                {
                                    if(octinycache.find(v.node)==octinycache.end()){
                                        b.expandBy(v.node->ibox);
                                        octinycache.insert(v.node);
                                    }
                                }
                            }
                            else { return ;}
                        }
                }
            }
            alreadytested= tr.extension;
            tr.extension=b;
        }

       // assert(tr.extension.valid(dims));
        for (int zz = tr.extension.z_min; zz <=  tr.extension.z_max; ++zz) {
            for (int yy = tr.extension.y_min; yy <= tr.extension.y_max; ++yy) {
                for (int xx = tr.extension.x_min; xx <=  tr.extension.x_max; ++xx) {
                    auto & v2=voxels[xx+dims*yy + dims*dims* zz];
                    if(v2.node->occupied)cptsolid++;
                    else cptfree++;
                    if(v2.boxid != box.id){
                        if( v2.boxid>=0) // !v2.node->occupied )
                        {}
                        else if ( v2.node->occupied){// boxid<0){////
                        //cptsolid++;
                        }
                    }                        else if ( v2.node->occupied){// boxid<0){////
                        //cptsolid++;
                    }
                }
            }
        }
        float ret=0; //density =oqp / dims3
        //     if(cptsolid*dims*dims*dims >= oqpcount*(tr.extension.get_volume()))
        //    if(cptsolid*100>= 1*(tr.extension.get_volume())) 10% is too much 1% pass(haven't wait end) 5%(too much portals)
          //   if(cptsolid*100>= 9*(tr.extension.get_volume()))
        if(((float)cptsolid)*mincellvolume>2300.0)//15.0..130.0:graph size: 1731 / portalcount: 26116                max connexity: 95
            return;
            //if(cptsolid *2>= (tr.extension.get_volume()))return;
        if(cptfree>0)ret+=(float)(box.get_volume()*box.get_volume())/(float)(cptfree);//
        else ret=std::numeric_limits<float>::max();
        // if(cptsolid>0) ret+= (1.0*(float)cptsolid);
        // else ret+=0000000.0;
        tr.score = ret;
        return;

        for (int zz = tr.extension.z_min; zz <=  tr.extension.z_max; ++zz) {
            for (int yy = tr.extension.y_min; yy <= tr.extension.y_max; ++yy) {
                for (int xx = tr.extension.x_min; xx <=  tr.extension.x_max; ++xx) {
                    auto & v2=voxels[xx+dims*yy + dims*dims* zz];
                    if(v2.boxid != box.id && v2.boxid>=0) // !v2.node->occupied )
                        cptfree++;
                    if (v2.node->occupied){// boxid<0){//// Obstacle ou déjà pris par une autre boîte v2.boxid != box.id &&
                        cptsolid++;

                    }
                }
            }
        }
        //float ret=0;
        if(cptsolid>tr.extension.get_volume()/2)return;
        if(cptfree+cptsolid>0)ret+=(float)(box.get_volume()*box.get_volume())/(float)(cptfree+cptsolid);//
        else ret=std::numeric_limits<float>::max();
         tr.score = ret;
         return;


        //stat neigbors
        int oldportals=evaluateNeighboorhood(box);
        b=tr.extension;
        b.x_min = std::min(box.x_min, b.x_min); b.y_min = std::min(box.y_min, b.y_min); b.z_min = std::min(box.z_min, b.z_min);
        b.x_max = std::max(box.x_max, b.x_max); b.y_max = std::max(box.y_max, b.y_max); b.z_max = std::max(box.z_max, b.z_max);
        int newportals=evaluateNeighboorhood(b);

        if(oldportals==std::numeric_limits<int>::max())
            //TODO: fix evaluateNeighboorhood
            return;
        if(oldportals<newportals)
            tr.score=std::numeric_limits<float>::max();
        else if(oldportals==newportals)//no progression
            tr.score = 100;
        else tr.score=1.0f/(float)(oldportals-newportals); ///inversed progression

        return ;//float(cptsolid)/(float)cpt;
    };

    auto expand_face=[&](BoxI& box, int dx_min, int dy_min, int dz_min, int dx_max, int dy_max, int dz_max,const BoxI& extension)->bool {
        box.expandBy(extension);
        // box.x_min = std::min(box.x_min, extension.x_min); box.y_min = std::min(box.y_min, extension.y_min); box.z_min = std::min(box.z_min, extension.z_min);
        // box.x_max = std::max(box.x_max, extension.x_max); box.y_max = std::max(box.y_max, extension.y_max); box.z_max = std::max(box.z_max, extension.z_max);
        for (int zz = box.z_min; zz <=  box.z_max; ++zz) {
            for (int yy = box.y_min; yy <= box.y_max; ++yy) {
                for (int xx = box.x_min; xx <=  box.x_max; ++xx) {
                    //    assert(voxels[xx+dims*yy + dims*dims* zz].node->occupied == false);
                    voxels[xx+dims*yy + dims*dims* zz].boxid = box.id;
                }
            }
        }

        return true;
    };


    std::vector< int> toremove;
    float  minscores;
    BoxI   minscoresbox;
    std::set<OctreeNode*> minfaggocited;
    std::vector<OctreeNode*> leaveslabel;
    BoxI minExtension;
    int minscoresfaces;


    std::array<TryResult,6> facescore;
    BoxI basebox;
    auto currentleafdepth=maxDepth+1;//prevent tinies underlod as seed
//1) first pass by label to speed up cell merging
    ///loop over label
    if(false)  for(currentlabel=1;currentlabel<maxlabel;currentlabel++)
    {
        leaveslabel.clear();
        getocbylabel(currentlabel,leaveslabel);
        //auto &leaveslabel=ocbylabel[currentlabel];

        for (const auto& leaf : leaveslabel)
            if(!leaf->occupied &&leaf->depth<=currentleafdepth){//prevent tinies underlod as seed
                BoxI newbox=leaf->ibox;
                newbox.id = next_id++;
                boxes.insert(newbox);
                //pq.emplace(newbox.id,newbox);
                // Assigner initialement les voxels d'origine de la graine à cette boîte
                for (int z = newbox.z_min; z <= newbox.z_max; ++z) {
                    for (int y = newbox.y_min; y <= newbox.y_max; ++y) {
                        for (int x = newbox.x_min; x <= newbox.x_max; ++x) {

                            assert( voxels[x+ dims* y + dims*dims* z].boxid<=0);//no taged
                            voxels[x + dims* y + dims*dims* z].boxid = newbox.id;
                        }
                    }
                }

            }
        //currentleafdepth++;



        //std::unordered_map<Box*, std::array<float,6>, CompareBoxptr> scores;
        bool expanded = true;

        // Assigner initialement les voxels d'origine de la graine à cette boîte
        // for (int z = current.z_min; z <= current.z_max; ++z) {
        //     for (int y = current.y_min; y <= current.y_max; ++y) {
        //         for (int x = current.x_min; x <= current.x_max; ++x) {
        //           voxels[current.x_min + dims* current.y_min + dims*dims* current.z_min] = current.id;
        //         }
        //     }
        // }
        //std::pair<float, BoxI>  minscores;

        minscores = std::numeric_limits<float>::max();
        minscoresbox = basebox;

        std::cout << "[DEBUG] Taille de la map : " << boxes.pq.size() << std::endl;
        // auto mapsize = pq.size();
        // // 2. Tentez un accès direct via un itérateur brut sans boucle range-based
        // if (!pq.empty()) {
        //     auto it = pq.begin();
        //     std::cout << "[DEBUG] Premier ID trouvé au begin() : " << it->second.id << std::endl;
        // }
        // // S'assurer que les variables ne partagent pas la même adresse
        // std::cout << "[DEBUG] Adresse de minscores.first : " << &minscores << std::endl;
        // std::cout << "[DEBUG] Adresse de la map           : " << &pq << "\n";
        // if (!pq.empty()) {
        //     std::cout << "[DEBUG] Adresse du 1er élém. map   : " << &(pq.begin()->first) << std::endl;
        // }
        ///flood fill empties
       while(true){
            minscores  = std::numeric_limits<float>::max();
            minscoresbox = basebox;
            //first : check for most profitable face to expand
            // for(std::unordered_map< BoxI,  std::set<OctreeNode*>>::const_iterator
            //          currentboxandfagocited=pq.begin();
            //      currentboxandfagocited!=pq.end();
            //      currentboxandfagocited++)
            for(const auto& [id,currentboxp] :boxes.searchpq)
            {
                BoxI &currentbox=*currentboxp;

                auto &vox=voxels[currentbox.x_min + dims* currentbox.y_min + dims*dims* currentbox.z_min].boxid;
                // Si le centre ou une partie de cette feuille a déjà été mangée par une plus grosse boîte, on l'ignore
                if (vox != 0 && vox!=currentbox.id) {
                    //toremove.push_back(currentbox);//const_cast<BoxI*>(&currentbox));

                    //debug confirm
                    // for (int z =  0; z <= dims-1; ++z) {
                    //     for (int y =0; y <= dims-1; ++y) {
                    //         for (int x = 0; x <= dims-1; ++x) {
                    //             assert( voxels[x+ dims* y + dims*dims* z].boxid!=currentbox.id);//no taged

                    //         }
                    //     }
                    // }

                    continue;
                }
                // else                for (int z = currentbox.z_min; z <= currentbox.z_max; ++z) {
                //         for (int y = currentbox.y_min; y <= currentbox.y_max; ++y) {
                //             for (int x = currentbox.x_min; x <= currentbox.x_max; ++x) {
                //                 assert( voxels[x+ dims* y + dims*dims* z].boxid==currentbox.id);//no taged

                //             }
                //         }
                //     }
                // Boucle d'expansion géométrique dans les 6 directions
                // Tenter d'étendre chaque face l'une après l'autre
                // Arguments: dx_min, dy_min, dz_min, dx_max, dy_max, dz_max
                float faceminscore=std::numeric_limits<float>::max();
                int minface=std::numeric_limits<int>::max();
                for(uint8_t f=0; f<6; ++f)
                {

                    // cfaces[f].first,faces[f].second
                    facescore[f].score = std::numeric_limits<float>::max();
                    facescore[f].extension = currentbox;
                    //facescore[f].faggocitedcandidates.clear();

                    try_expand_face(currentbox,facescore[f], fs[f][0], fs[f][1],fs[f][2], fs[f][3], fs[f][4], fs[f][5],true);
                    if(facescore[f].score<faceminscore)
                    {
                        minface=f;
                        faceminscore=facescore[f].score;
                    }
                }

                if(faceminscore<minscores)
                {
                    minscores=faceminscore;
                    minscoresbox=currentbox;//const_cast<const BoxI*>(&currentbox);
                    minscoresfaces=minface;
                    //   minfaggocited=facescore[minface].faggocitedcandidates;
                    minExtension=facescore[minface].extension;
                    //break;//break on result to speed up process (no more competition)
                }
            }

            //if eat more no more
            if(minscores==std::numeric_limits<float>::max()) {
                //pqfreezed.insert(pq.begin(),pq.end());
                //pq.clear();
                if(currentleafdepth<=maxDepth){//not hapen anymore
                    ///add little ones
                    for(auto l:leaves)if(l->depth==currentleafdepth && !l->occupied){
                            //if ! l contains in pq
                            bool toadd=true;
                            for(const auto & boxp:boxes.pqfreezed){
                                auto box=*boxp;
                                if(l->ibox.x_max<=box.x_max && l->ibox.x_min>=box.x_min &&
                                    l->ibox.y_max<=box.y_max && l->ibox.y_min>=box.y_min &&
                                    l->ibox.z_max<=box.z_max && l->ibox.z_min>=box.z_min) {toadd=false;
                                    break;}
                            }
                            if(toadd){
                                BoxI newbox=l->ibox;
                                newbox.id = next_id++;
                                boxes.insert(newbox);
                              //  pq.emplace(newbox.id,newbox );
                                // Assigner initialement les voxels d'origine de la graine à cette boîte
                                for (int z = newbox.z_min; z <= newbox.z_max; ++z) {
                                    for (int y = newbox.y_min; y <= newbox.y_max; ++y) {
                                        for (int x = newbox.x_min; x <= newbox.x_max; ++x) {
                                            assert( voxels[x+ dims* y + dims*dims* z].boxid<=0);//no taged
                                            voxels[x+ dims* y + dims*dims* z].boxid = newbox.id;
                                        }
                                    }
                                }
                            }
                        }

                    currentleafdepth++;///
                    continue;
                }
                break;
            }
            int test=0;
            //  for(auto &f:pq)test+=f.second.size();
            //   assert(test>=mapsize);
            //  //actual extension

            auto elec=boxes.searchpq.find(minscoresbox.id);
            assert(elec!=boxes.searchpq.end());
            assert(elec->second->id==minscoresbox.id);
            // for(auto & f:minfaggocited)elec->second.insert(f);
            //elec->second.insert(minfaggocited.begin(),minfaggocited.end());
            int f=minscoresfaces;
            //assert(f>=0&&f<6);
            //second : apply expansion


            boxes.pq.erase(elec->second.get());

            expand_face(const_cast<BoxI&>(*elec->second),fs[f][0], fs[f][1],fs[f][2], fs[f][3], fs[f][4], fs[f][5] , minExtension);
            boxes.pq.insert(elec->second.get());

            //purge faggocited
            for(const auto& [id,currentboxp] :boxes.searchpq)
            {
                auto currentbox=*currentboxp;
                auto &vox=voxels[currentbox.x_min + dims* currentbox.y_min + dims*dims* currentbox.z_min].boxid;
                if (vox != 0 && vox!=currentbox.id) {
                    toremove.push_back(id);
                    //debug confirm
                    for (int z =  0; z <= dims-1; ++z) {
                        for (int y =0; y <= dims-1; ++y) {
                            for (int x = 0; x <= dims-1; ++x) {
                                assert( voxels[x+ dims* y + dims*dims* z].boxid!=currentbox.id);//no taged

                            }
                        }
                    }

                    continue;
                }
            }
            for(auto  r:toremove)
                boxes.eraseById( r);

            toremove.clear();
            std::cout<<"\r"<<boxes.searchpq.size()<<std::flush;
        }

        // pq .insert(pqfreezed.begin(),pqfreezed.end());
        //save label cells before processing next label
       boxes. pqfreezed .insert(boxes.pq.begin(),boxes.pq.end());
        boxes.pq.clear();
    }

    boxes.pq=std::move(boxes.pqfreezed);

    //DEBUG
    for (const auto& leaf : leaves)
        if(!leaf->occupied &&leaf->depth<=currentleafdepth){//prevent tinies underlod as seed
            BoxI newbox=leaf->ibox;
            newbox.id = next_id++;
            boxes.insert(newbox);
            //pq.emplace(newbox.id,newbox);
            // Assigner initialement les voxels d'origine de la graine à cette boîte
            for (int z = newbox.z_min; z <= newbox.z_max; ++z) {
                for (int y = newbox.y_min; y <= newbox.y_max; ++y) {
                    for (int x = newbox.x_min; x <= newbox.x_max; ++x) {
                        assert( voxels[x+ dims* y + dims*dims* z].boxid<=0);//no taged
                        voxels[x + dims* y + dims*dims* z].boxid = newbox.id;
                    }
                }
            }

        }

    oqpcount=0;
    for (int z =0 ; z < dims; ++z) {
        for (int y = 0; y < dims; ++y) {
            for (int x = 0; x < dims; ++x) {
                if (voxels[x+dims*y+dims*dims*z ].node->occupied) oqpcount++;
            }}}
    std::cout<<oqpcount<<" occupied"<<std::endl;

    while(true){
        minscores  = std::numeric_limits<float>::max();
        minscoresbox = basebox;
        int lastvolume=0;//(*boxes.pq.begin())->get_volume();
        for(const auto& currentboxp :boxes.pq)
        {
            auto &currentbox=*currentboxp;
            int curvolume=currentbox.get_volume();
            if(curvolume>lastvolume &&minscores  != std::numeric_limits<float>::max())
                break;
            lastvolume=curvolume;

            auto &vox=voxels[currentbox.x_min + dims* currentbox.y_min + dims*dims* currentbox.z_min].boxid;
            if (vox != 0 && vox!=currentbox.id) {
                continue;
            }

            float faceminscore=std::numeric_limits<float>::max();
            int minface=std::numeric_limits<int>::max();
            for(uint8_t f=0; f<6; ++f)
            {
                facescore[f].score = std::numeric_limits<float>::max();
                facescore[f].extension = currentbox;

                try_expand_face(currentbox,facescore[f], fs[f][0], fs[f][1],fs[f][2], fs[f][3], fs[f][4], fs[f][5],false);
                if(facescore[f].score<faceminscore)
                {
                    minface=f;
                    faceminscore=facescore[f].score;
                }
            }

            if(faceminscore<minscores)
            {
                minscores=faceminscore;
                minscoresbox=currentbox;//const_cast<const BoxI*>(&currentbox);
                minscoresfaces=minface;
                minExtension=facescore[minface].extension;
                //break;//break on result to speed up process (no more competition)
            }
        }

        //break condition
        if(minscores==std::numeric_limits<float>::max()) break;

        //actual extension
        auto elec=boxes.searchpq.find(minscoresbox.id);
        assert(elec!=boxes.searchpq.end());
        assert(elec->second->id==minscoresbox.id);
        int f=minscoresfaces;
        //assert(f>=0&&f<6);
        //second : apply expansion

        boxes.pq.erase(elec->second.get());
        expand_face(const_cast<BoxI&>(*elec->second),fs[f][0], fs[f][1],fs[f][2], fs[f][3], fs[f][4], fs[f][5] , minExtension);

        boxes.pq.insert(elec->second.get());
        //purge faggocited
        for(const auto& [id,currentboxp] :boxes.searchpq)
        {
            auto& currentbox=*currentboxp;
            auto &vox=voxels[currentbox.x_min + dims* currentbox.y_min + dims*dims* currentbox.z_min].boxid;
            if (vox != 0 && vox!=currentbox.id) {
                toremove.push_back(currentbox.id);
                //debug confirm
                for (int z =  0; z <= dims-1; ++z) {
                    for (int y =0; y <= dims-1; ++y) {
                        for (int x = 0; x <= dims-1; ++x) {
                            assert( voxels[x+ dims* y + dims*dims* z].boxid!=currentbox.id);//no taged
                        }
                    }
                }
                continue;
            }
        }
        for(auto  r:toremove)boxes.eraseById(r);// assert(boxes.searchpq.erase(r)!=0);
        toremove.clear();
        std::cout<<"\r"<<boxes.searchpq.size()<<std::flush;
    }
    std::cout<<std::endl<<boxes.searchpq.size()<<" elements in the graph before tiny nodes reduction"<<std::endl;

    ///flood fill minimizing portals
   while(true){
        minscores = std::numeric_limits<float>::max();
        minscoresbox = basebox;
        //first : check for most profitable face to expand
        int lastvolume=0,fok=0;
        for(const auto&currentboxp :boxes.pq)
        {
            auto &currentbox=*currentboxp;
            int curvolume=currentbox.get_volume();
            if(curvolume>lastvolume &&minscores  != std::numeric_limits<float>::max())
                break;
            lastvolume=curvolume;
            float faceminscore=std::numeric_limits<float>::max();
            int minface=std::numeric_limits<int>::max();
            for(uint8_t f=0; f<6; ++f)
            {
                facescore[f].score = std::numeric_limits<float>::max();
                facescore[f].extension = currentbox;

                try_expand_face_minimize_portals(currentbox,facescore[f], fs[f][0], fs[f][1],fs[f][2], fs[f][3], fs[f][4], fs[f][5]);
                if(facescore[f].score<faceminscore)
                {
                    minface=f;
                    faceminscore=facescore[f].score;
                }
            }

            if(faceminscore<minscores)
            {
                minscores=faceminscore;
                minscoresbox=currentbox;//const_cast<const BoxI*>(&currentbox);
                minscoresfaces=minface;
                minExtension=facescore[minface].extension;
                 break;//break on result to speed up process (no more competition)
            }
        }

        //if eat more than 100 solidcellunit in a row
        if(minscores==std::numeric_limits<float>::max()) break;

        //actual extension
        auto elec=boxes.searchpq.find(minscoresbox.id);
        assert(elec!=boxes.searchpq.end());
        int f=minscoresfaces;

        boxes.pq.erase(elec->second.get());
        expand_face(const_cast<BoxI&>(*elec->second),fs[f][0], fs[f][1],fs[f][2], fs[f][3], fs[f][4], fs[f][5] , minExtension);
        boxes.pq.insert(elec->second.get());

        for(const auto& [id,currentboxp] :boxes.searchpq)
        {
            auto currentbox=*currentboxp;
            auto &vox=voxels[currentbox.x_min + dims* currentbox.y_min + dims*dims* currentbox.z_min].boxid;
            if ( vox!=currentbox.id) {
                toremove.push_back(currentbox.id);
                continue;
            }
        }
        for(auto  r:toremove) boxes.eraseById(r);//assert(boxes.searchpq.erase(r)!=0);
        toremove.clear();

        std::cout<<"\r"<<boxes.searchpq.size()<<std::flush;
        assert(elec->second->valid(dims));
    }

    std::cout<<std::endl<<boxes.searchpq.size()<<" elements in the graph after tiny nodes reduction"<<std::endl;


    //debug ensure soverage
    BoxI testbox;
    for(auto&v:voxels){
        testbox.id=v.boxid;
        if(v.boxid>0){
            auto fok=boxes.searchpq.find(v.boxid);
            assert(fok!=boxes.searchpq.end());
            assert(v.node->ibox.x_min>=fok->second->x_min &&v.node->ibox.y_min>=fok->second->y_min &&v.node->ibox.z_min>=fok->second->z_min &&
                   v.node->ibox.x_max<=fok->second->x_max &&v.node->ibox.y_max<=fok->second->y_max &&v.node->ibox.z_max<=fok->second->z_max);
        }
    }
    //parse remaining non faggocited to build graph
  auto getOccupiedLeaves=[&](auto&&self, const AABB& bounds, OctreeNode&current, std::set<OctreeNode*> &oqpleaves)->void{
        if(! bounds.intersects(current.bounds) &&! bounds.contains(current.bounds)) return;
        if(current.terminal()||current.depth==maxDepth-3){ if(current.occupied)oqpleaves.insert(&current);
            return;
        }else{
            for(auto &c:current.children)
                self(self,bounds,*c.get(),oqpleaves);
        }
    };
   // AABB totalbound;
    for(const auto&  currentboxandfagocited:boxes.searchpq)
    {
       //Vec3 cameraPos(0.0,-19.0,0.0);
       BoxI current=*currentboxandfagocited.second;
        //BoxI current =pq.find(current2)->first;
        assert(current.valid(dims));
        //auto current=currentboxandfagocited.first;
        GraphNode * newgraphnode=new GraphNode(graph);
        //std::copy(currentboxandfagocited.begin(), currentboxandfagocited.end(), newgraphnode->octNodes.end());
        //for(auto& fagocited:currentboxandfagocited)newgraphnode->octNodes.push_back(fagocited);
        //TODO find intersecting occupied octree nodes in neighboor (see createPortalIfRequired)
         newgraphnode->bounds= getAABBFromXYZ(current.x_min, current.y_min, current.z_min,current.x_min, current.y_min, current.z_min, this->bounds);
        AABB bmax = getAABBFromXYZ(current.x_max, current.y_max, current.z_max, current.x_max, current.y_max, current.z_max, this->bounds);
        newgraphnode->bounds.max = bmax.max;

        ///HARD DEBUG assume octnode untouched
        //newgraphnode->bounds=getAABBFromXYZ(current.x_min, current.y_min, current.z_min,current.x_max, current.y_max, current.z_max, this->bounds);

        //find embed occupied leaf
        getOccupiedLeaves(getOccupiedLeaves,newgraphnode->bounds,*this,newgraphnode->octNodes);

       // totalbound.expandBy(newgraphnode->bounds);
        graph->children.emplace_back(newgraphnode);

    }

    /// portal creation
//maxconnectivity

    //create portals between graph node in f face
    auto curgraph= graph->children.begin();
    auto createportal=[&](Boxfield& v,int f,//uint dirx, uint diry, uint dirz,
                           const AABB&b,int portalid)->void
    {if( v.node->occupied ||portalid<0) return;
        Vec3 vCorner[8];
        vCorner[0] = {b.min.x, b.min.y, b.min.z};
        vCorner[1] = {b.max.x, b.min.y, b.min.z};
        vCorner[2] = {b.min.x, b.max.y, b.min.z};
        vCorner[3] = {b.max.x, b.max.y, b.min.z};
        vCorner[4] = {b.min.x, b.min.y, b.max.z};
        vCorner[5] = {b.max.x, b.min.y, b.max.z};
        vCorner[6] = {b.min.x, b.max.y, b.max.z};
        vCorner[7] = {b.max.x, b.max.y, b.max.z};
        const unsigned* triIdx = boxIndices + (f * 6);
        for (int t = 0; t < 6; ++t) {
            unsigned cornerIdx = triIdx[t];
            Vec3 const& corner = vCorner[cornerIdx];
            //debug ensure vertex in the cell
            assert(  curgraph->get()->bounds.contains(corner));

            std::uint32_t vid = addVertex(corner,portalid);
           // portalspointsindices[portalid].push_back(static_cast<decltype(portalspointsindices[0])::value_type>(vid));
             portalspointsindices[portalid].push_back(static_cast<uint>(vid));
        }

    };
    AABB temp;
    struct Vec3i{ int x,y,z; };
    auto createPortalIfRequired=[&](const Boxfield&v,std::unordered_map<int,int>& box2portal)->int
    {
        if(v.node->occupied){
            //select level with a lod TODO numlod as argument 3 hardcoded
            auto n=v.node;
            while(n->depth>maxDepth-3) n=n->parent;
            curgraph->get()->octNodes.insert(n);
            return -1;
        }else
        if(v.boxid<=0)//
        {            
            //no portal found
            std::cout<<"coverage is not total!!!!!"<<v.boxid<<" "<<(uint)v.node->depth<<std::endl;
            return -1;
        }
        auto mapit = box2portal.find( v.boxid);
        if(mapit !=box2portal.end())
            return mapit->second;
        else
        ///create new link and portal to boxid
        {
            int ret=(*curgraph)->links.size();
            assert(ret<MAX_PORTAL_PER_GRAPHNODE);
            box2portal[ v.boxid]=ret;
            auto p = new Portal();
            p->links[0]=(*curgraph).get();
            int gidx=0;
            for(auto &cur:boxes.searchpq){
                if(v.boxid==cur.second->id){ break;}
                ++gidx;
            }
            assert(gidx<boxes.searchpq.size());
            p->links[1] = graph->children[gidx].get();
            if( p->links[1]== p->links[0]){
                delete p; return -1;
            }
            (*curgraph)->links.push_back(p);
            //p->links[1] ->links.push_back(p); //dont set links we're not reposnsible
            //later find remove share duplicated portals
            return ret;
        }
    };
    int pid;
    assert(boxes.searchpq.size()==graph->children.size());
    for(auto &cur:boxes.searchpq)
    {
        auto& current=*cur.second;
        std::unordered_map<int,int> box2portal;

        int test_x_min =((int) current.x_min) -1;if(test_x_min<0) test_x_min=0;//return std::numeric_limits<int>::max();
        int test_x_max =((int) current.x_max) +1; if(test_x_max>=dims) test_x_max=dims-1; //return std::numeric_limits<int>::max();
        int test_y_min =((int) current.y_min) -1;if(test_y_min<0) test_y_min=0;// return std::numeric_limits<int>::max();
        int test_y_max =((int) current.y_max) +1;if(test_y_max>=dims) test_y_max=dims-1; // return std::numeric_limits<int>::max();
        int test_z_min =((int) current.z_min) -1;if(test_z_min<0) test_z_min=0;// return std::numeric_limits<int>::max();
        int test_z_max =((int) current.z_max) +1;if(test_z_max>=dims)  test_z_max=dims-1; //return std::numeric_limits<int>::max();
        int curf;
        for (int z = current.z_min; z <= current.z_max; ++z) {
            for (int y = current.y_min; y <= current.y_max; ++y) {
                curf = test_x_min;
                auto & v=voxels[curf +dims*y + dims*dims* z];
                pid = createPortalIfRequired(v,box2portal);
                temp = getAABBFromXYZ(curf,y,z,curf,y,z,this->bounds);
                createportal(v,1,temp,pid);

                curf = test_x_max;
                v=voxels[curf +dims*y + dims*dims* z];
                pid = createPortalIfRequired(v,box2portal);
                temp = getAABBFromXYZ(curf,y,z,curf,y,z,this->bounds);
                createportal(v,0,temp,pid);
            }
        }
        for (int z = current.z_min; z <= current.z_max; ++z) {
            for (int x = current.x_min; x <= current.x_max; ++x) {
                curf = test_y_min;
                auto & v=voxels[x+dims*(curf) + dims*dims* z];
                pid = createPortalIfRequired(v,box2portal);
                temp = getAABBFromXYZ(x,curf,z,x,curf,z,this->bounds);
                createportal(v,3,temp,pid);

                curf = test_y_max;
                v=voxels[x+dims*(curf) + dims*dims* z];
                pid = createPortalIfRequired(v,box2portal);
                temp = getAABBFromXYZ(x,curf,z,x,curf,z,this->bounds);
                createportal(v,2,temp,pid);
            }
        }
        for (int y = current.y_min; y <= current.y_max; ++y) {
            for (int x = current.x_min; x <= current.x_max; ++x) {
                curf =test_z_min;
                auto & v=voxels[x+dims*y + dims*dims* (curf)];
                pid = createPortalIfRequired(v,box2portal);
                temp = getAABBFromXYZ(x,y,(curf),x,y,(curf),this->bounds);
                createportal(v,5,temp,pid);

                curf = test_z_max;
                v=voxels[x+dims*y + dims*dims* (curf)];
                pid = createPortalIfRequired(v,box2portal);
                temp = getAABBFromXYZ(x,y,(curf),x,y,(curf),this->bounds);
                createportal(v,4,temp,pid);
            }
        }
        // Affect Geomerty
        pid=0;
        assert((*curgraph)->links.size()<MAX_PORTAL_PER_GRAPHNODE);
        for( auto p: (*curgraph)->links)
        {
            p->portalGeometryIndices = portalspointsindices[pid];
            p->portalGeometryVertices = portalspointsvert[pid];
            for(auto & v:p->portalGeometryVertices){
                p->bounds.expandBy(v);
                assert(curgraph->get()->bounds.contains(v));
            }
            assert(curgraph->get()->bounds.contains(p->bounds));
            portalspointsindices[pid].clear();
            portalspointsvert[pid].clear();
            vertMap[pid++].clear();
        }

        assert((*curgraph)->links.size()<MAX_PORTAL_PER_GRAPHNODE);
        curgraph++;

    }
    assert(curgraph==graph->children.end());
/// find duplicate links and remove them
    // for(auto &g:graph->children)
    // {
    //     for(auto & l:g->links)
    //     {
    //         auto &g2 = l->links[1];
    //         //find twin link
    //         auto &twin = l;
    //         int twinlinkidx = 0;
    //         for(auto & l2:g2->links) {
    //             if(l2->links[1] == g.get()) { twin = l2; break; }
    //             twinlinkidx++;
    //         }
    //         if(twin!=l){
    //             //remove twin
    //             g2->links[twinlinkidx] = l;
    //             delete twin;
    //         }
    //     }
    // }

    //stats results
    int portalcount = 0, maxportalcount = 0;
    for(auto &g:graph->children){
        assert(g->links.size()<MAX_PORTAL_PER_GRAPHNODE);
        if(maxportalcount<g->links.size())
            maxportalcount = g->links.size();
        portalcount+=g.get()->links.size();
    }
    std::cout<<"graph size: "<<graph->children.size()<<" / portalcount: "<<portalcount<<std::endl;
    std::cout<<"max connexity: "<<maxportalcount<<std::endl;
}

#if 1
 bool OctreeNode::buildselfBoundGeometry(const uint8_t targetlevel, const uint8_t maxdepth) {
    // Reset geometry buffers
  //   boundpointsvert.clear();
  //   boundpointsind.clear();

    bool havenextlod = false;
   // auto starti = boundpointsind.size();
   // auto startv = boundpointsvert.size();

    std::unordered_map<Key, std::uint32_t, KeyHash> vertMap;
    vertMap.reserve(4096);

    //rebuild vertmap from existing
    for(auto &ind:boundpointsind){
        Key k;
        auto v = boundpointsvert[ind];
        memcpy(&k.x, &v.x, sizeof(float));
        memcpy(&k.y, &v.y, sizeof(float));
        memcpy(&k.z, &v.z, sizeof(float));
        vertMap[k]=ind;
    }

    auto addVertex = [&](const Vec3& v) -> std::uint32_t {
        Key k;
        static_assert(sizeof(float) == sizeof(std::uint32_t), "requires 32-bit float");
        memcpy(&k.x, &v.x, sizeof(float));
        memcpy(&k.y, &v.y, sizeof(float));
        memcpy(&k.z, &v.z, sizeof(float));
        auto it = vertMap.find(k);
        if (it != vertMap.end()) return it->second;
        std::uint32_t idx = static_cast<std::uint32_t>(boundpointsvert.size());
        boundpointsvert.push_back(v);
        vertMap.emplace(k, idx);
        return idx;
    };
    // Helper: collect terminal leaves intersecting 'query' (prune by AABB intersection)
    std::function<void(const OctreeNode*, const AABB&, std::vector<const OctreeNode*>&)> collectIntersecting;
    collectIntersecting = [&](const OctreeNode* node, const AABB& query, std::vector<const OctreeNode*>& out) {
        if (!node) return;
        if (!node->bounds.intersects(query)) return; // prune
        if (node->terminal()) {
            out.push_back(node);
            return;
        }
        for (const auto& c : node->children) collectIntersecting(c.get(), query, out);
    };
    // post-order traversal: children first so child geometry exists before parent aggregation

    auto process = [&](auto&& self, OctreeNode* node) -> void {
        // auto process = [&](OctreeNode* node) {
        if (!node) return;

        if (!node->terminal()) {
            // recurse into children first
            for (const auto& c : node->children) self(self,c.get());
            // Parent aggregation is implicit because we use a single global (deduped) vertex/index buffer.
            return;
        }

        // terminal leaf: only emit geometry for occupied leaves
        if (!node->occupied) return;
        havenextlod=havenextlod||node->depth==maxdepth;

        const AABB& b = node->bounds;

        // build cube 8 corners consistent with boxIndices mapping:
        // 0:(min,min,min), 1:(max,min,min), 2:(min,max,min), 3:(max,max,min),
        // 4:(min,min,max), 5:(max,min,max), 6:(min,max,max), 7:(max,max,max)
        Vec3 vCorner[8];
        vCorner[0] = {b.min.x, b.min.y, b.min.z};
        vCorner[1] = {b.max.x, b.min.y, b.min.z};
        vCorner[2] = {b.min.x, b.max.y, b.min.z};
        vCorner[3] = {b.max.x, b.max.y, b.min.z};
        vCorner[4] = {b.min.x, b.min.y, b.max.z};
        vCorner[5] = {b.max.x, b.min.y, b.max.z};
        vCorner[6] = {b.min.x, b.max.y, b.max.z};
        vCorner[7] = {b.max.x, b.max.y, b.max.z};


        // faces in the rest of the code use order: X-,X+,Y-,Y+,Z-,Z+
        const std::array<std::pair<Axis, Direction>, 6> faces = {
            std::make_pair(Axis::X, Direction::Negative),
            std::make_pair(Axis::X, Direction::Positive),
            std::make_pair(Axis::Y, Direction::Negative),
            std::make_pair(Axis::Y, Direction::Positive),
            std::make_pair(Axis::Z, Direction::Negative),
            std::make_pair(Axis::Z, Direction::Positive)
        };
        bool facedone=false;
        // for each face, collect neighbors and decide whether it's a boundary face  faces.size();
        for (std::size_t f = 0; f < 6; ++f) {
            // face slab thickness: tiny but proportional to node size to avoid FP misses w/ coarser neighbors
            // const float sizeX = b.max.x - b.min.x;
            // const float sizeY = b.max.y - b.min.y;
            // const float sizeZ = b.max.z - b.min.z;
            // const float eps = std::max({sizeX, sizeY, sizeZ}) * 1e-6f + 1e-1f;

            // AABB faceAABB;
            // switch (f) {
            // case 0: // NegX
            //     faceAABB.min = { b.min.x - eps, b.min.y+eps, b.min.z+eps };
            //     faceAABB.max = { b.max.x- eps , b.max.y-eps, b.max.z-eps };
            //     break;
            // case 1: // PosX
            //     faceAABB.min = { b.min.x +eps, b.min.y+eps, b.min.z+eps };
            //     faceAABB.max = { b.max.x + eps, b.max.y-eps, b.max.z-eps };
            //     break;
            // case 2: // NegY
            //     faceAABB.min = { b.min.x+eps, b.min.y - eps, b.min.z+eps };
            //     faceAABB.max = { b.max.x-eps, b.max.y-eps , b.max.z-eps };
            //     break;
            // case 3: // PosY
            //     faceAABB.min = { b.min.x+eps, b.min.y+eps , b.min.z+eps };
            //     faceAABB.max = { b.max.x-eps, b.max.y + eps, b.max.z -eps};
            //     break;
            // case 4: // NegZ
            //     faceAABB.min = { b.min.x+eps, b.min.y+eps, b.min.z - eps };
            //     faceAABB.max = { b.max.x-eps, b.max.y-eps, b.max.z-eps  };
            //     break;
            // case 5: // PosZ
            //     faceAABB.min = { b.min.x+eps, b.min.y+eps, b.min.z  +eps};
            //     faceAABB.max = { b.max.x-eps, b.max.y-eps, b.max.z + eps };
            //     break;
            // default:
            //     continue;
            // }

            std::vector<const OctreeNode*> neighbors;
            // auto root=this;
            // while(root->parent)
            //     root = root->parent;
            // collectIntersecting(root, faceAABB, neighbors);
            //collectIntersecting(node->getNeighbor(faces[f].first, faces[f].second), faceAABB, neighbors);
            node->getNeighbors(faces[f].first, faces[f].second, neighbors);

            bool anyNeighborOccupied = false;
            for (const OctreeNode* nb : neighbors) {
                if (nb && nb->occupied&&nb!=node) {
                    //force contour decision  to little ones
                    if (nb->depth > node->depth) {
                        continue;
                    }{ anyNeighborOccupied = true; break; }
                }
            }
            if (anyNeighborOccupied) continue; // internal face, skip
            facedone=true;
            // This face is on the boundary: emit its two triangles using precomputed CCW indices.
            const unsigned* triIdx = boxIndices + (f * 6); // 6 indices (2 triangles) per group

            for (int t = 0; t < 6; ++t) {
                unsigned cornerIdx = triIdx[t];
                Vec3 const& corner = vCorner[cornerIdx];
                std::uint32_t vid = addVertex(corner);
                // rely on implicit conversion when pushing into boundpointsind (value_type may be uint16 or uint32)
                boundpointsind.push_back(static_cast<decltype(boundpointsind)::value_type>(vid));
            }
        }
        if(!facedone)
            facedone=false;
    };

        process(process,this);



        return havenextlod;
}
#else
 bool OctreeNode ::buildselfBoundGeometry(const uint8_t targetlevel, const uint8_t maxdepth) {
     // Reset geometry buffers
     //   boundpointsvert.clear();
     //   boundpointsind.clear();
     //   uint8_t curlod=0, lodcount=maxdepth-targetlevel-depth;
     //   uint8_t truncatemaxdepth=maxdepth-1;
     //   uint8_t tlevel = targetlevel+this->depth;
     // //  boundlodcount.push_back(0);//start af 1st lod

     bool havenextlod = false;
     auto starti = boundpointsind.size();
     auto startv = boundpointsvert.size();


     // Precomputed CCW cube indices by faces (groups: Z-, Z+, Y-, Y+, X-, X+)
     static const unsigned boxIndices[] = {
         0,1,2, 1,3,2,    // Z-
         4,6,5, 5,6,7,    // Z+
         0,4,1, 1,4,5,    // Y-
         2,3,6, 3,7,6,    // Y+
         0,2,4, 2,6,4,    // X-
         1,5,3, 3,5,7     // X+
     };
     // static const unsigned boxIndices[] = {
     //     0,2,1, 1,2,3,    // Z-
     //     4,5,6, 5,7,6,    // Z+
     //     0,1,4, 1,5,4,    // Y-
     //     2,6,3, 3,6,7,    // Y+
     //     0,4,2, 2,4,6,    // X-
     //     1,3,5, 3,7,5     // X+
     // };
     const int faceToBoxGroup[6] = {4, 5, 2, 3, 0, 1}; // Map (X-,X+,Y-,Y+,Z-,Z+) -> groups above

     // small helper to produce face corners in CCW outward order for face f (0..5)
     auto faceCorners = [](const AABB& b, std::size_t f, Vec3 out[4]) {
         switch (f) {
         case 0: // X- (x = min.x)  (v0..v3 CCW looking from outside: -X)
             out[0] = {b.min.x, b.min.y, b.min.z};
             out[1] = {b.min.x, b.max.y, b.min.z};
             out[2] = {b.min.x, b.max.y, b.max.z};
             out[3] = {b.min.x, b.min.y, b.max.z};
             break;
         case 1: // X+ (x = max.x)
             out[0] = {b.max.x, b.min.y, b.min.z};
             out[1] = {b.max.x, b.min.y, b.max.z};
             out[2] = {b.max.x, b.max.y, b.max.z};
             out[3] = {b.max.x, b.max.y, b.min.z};
             break;
         case 2: // Y- (y = min.y)
             out[0] = {b.min.x, b.min.y, b.min.z};
             out[1] = {b.min.x, b.min.y, b.max.z};
             out[2] = {b.max.x, b.min.y, b.max.z};
             out[3] = {b.max.x, b.min.y, b.min.z};
             break;
         case 3: // Y+ (y = max.y)
             out[0] = {b.min.x, b.max.y, b.min.z};
             out[1] = {b.max.x, b.max.y, b.min.z};
             out[2] = {b.max.x, b.max.y, b.max.z};
             out[3] = {b.min.x, b.max.y, b.max.z};
             break;
         case 4: // Z- (z = min.z)
             out[0] = {b.min.x, b.min.y, b.min.z};
             out[1] = {b.max.x, b.min.y, b.min.z};
             out[2] = {b.max.x, b.max.y, b.min.z};
             out[3] = {b.min.x, b.max.y, b.min.z};
             break;
         case 5: // Z+ (z = max.z)
             out[0] = {b.min.x, b.min.y, b.max.z};
             out[1] = {b.min.x, b.max.y, b.max.z};
             out[2] = {b.max.x, b.max.y, b.max.z};
             out[3] = {b.max.x, b.min.y, b.max.z};
             break;
         default:
             for (int i=0;i<4;++i) out[i] = {0,0,0};
         }
     };

     // Dedup vertices (bit-exact): map Key -> global vertex index (size_t)
     struct Key { std::uint32_t x,y,z; bool operator==(Key const& o) const noexcept { return x==o.x && y==o.y && z==o.z; } };
     struct KeyHash { std::size_t operator()(Key const& k) const noexcept {
             return (static_cast<std::size_t>(k.x) * 1664525u) ^ (static_cast<std::size_t>(k.y) * 22695477u) ^ (static_cast<std::size_t>(k.z) >> 1);
         } };
     std::unordered_map<Key, std::size_t, KeyHash> vertMap;
     vertMap.reserve(4096);

     //rebuild vertmap from existing
     for(auto &ind:boundpointsind){
         Key k;
         auto v = boundpointsvert[ind];
         memcpy(&k.x, &v.x, sizeof(float));
         memcpy(&k.y, &v.y, sizeof(float));
         memcpy(&k.z, &v.z, sizeof(float));
         vertMap[k]=ind;
     }

     auto addVertexGlobal = [&](const Vec3& v)->std::size_t {
         Key k;
         static_assert(sizeof(float)==sizeof(std::uint32_t), "float must be 32-bit");
         memcpy(&k.x, &v.x, sizeof(float));
         memcpy(&k.y, &v.y, sizeof(float));
         memcpy(&k.z, &v.z, sizeof(float));
         auto it = vertMap.find(k);
         if (it!=vertMap.end()) return it->second;
         std::size_t idx = boundpointsvert.size();
         boundpointsvert.push_back(v);
         vertMap.emplace(k, idx);
         return idx;
     };

     // Quad structure produced by each node
     struct Quad {
         std::size_t face; // 0..5: face id (X-,X+,Y-,Y+,Z-,Z+)
         Vec3 v[4];        // CCW outward
     };

     // collectIntersecting: collect terminal leaves intersecting an AABB (pruned by bounds.intersects)
     std::function<void(const OctreeNode*, const AABB&, std::vector<const OctreeNode*>&)> collectIntersecting;
     collectIntersecting = [&](const OctreeNode* node, const AABB& query, std::vector<const OctreeNode*>& out) {
         if (!node) return;
         if (!node->bounds.intersects(query)) return;
         if (node->terminal()) {
             out.push_back(node);
             return;
         }
         for (const auto& c : node->children) collectIntersecting(c.get(), query, out);
     };

     // process: returns vector<Quad> for subtree rooted at node (children-first)
     std::function<std::vector<Quad>(OctreeNode*)> process;
     process = [&](OctreeNode* node) -> std::vector<Quad> {
         std::vector<Quad> result;
         if (!node) return result;

         // Internal node: process children first and try to merge their face quads
         if (!node->terminal()) {
             // collect per-child quads
             std::array<std::vector<Quad>, 8> childQuads;
             std::array<OctreeNode*, 8> childPtr{};
             for (std::size_t i = 0; i < 8; ++i) {
                 childPtr[i] = node->children[i] ? node->children[i].get() : nullptr;
                 if (childPtr[i]) childQuads[i] = process(childPtr[i]);
             }

             // For each parent face try to merge 4 child face quads into one parent face quad
             // child index sets touching parent faces:
             static const int faceChildren[6][4] = {
                 {0,2,4,6}, // X-  (x=0)
                 {1,3,5,7}, // X+  (x=1)
                 {0,1,4,5}, // Y-  (y=0)
                 {2,3,6,7}, // Y+  (y=1)
                 {0,1,2,3}, // Z-  (z=0)
                 {4,5,6,7}  // Z+  (z=1)
             };

             for (std::size_t f = 0; f < 6; ++f) {
                 // We can only merge if each child has exactly one quad that matches the child's full face.
                 bool canMerge = true;
                 // expected child face corners for each child
                 Vec3 expectedCorners[4][4];

                 for (int ci = 0; ci < 4; ++ci) {
                     int childIndex = faceChildren[f][ci];
                     OctreeNode* cnode = childPtr[childIndex];
                     if (!cnode) { canMerge = false; break; } // missing child -> cannot merge
                     // child's expected face corners (in child's local bounds) for face f
                     faceCorners(cnode->bounds, f, expectedCorners[ci]);

                     // find a matching quad in childQuads[childIndex]
                     bool found = false;
                     for (auto it = childQuads[childIndex].begin(); it != childQuads[childIndex].end(); ++it) {
                         if (it->face != f) continue;
                         // exact match of 4 vertices (bit-exact)
                         bool match = true;
                         for (int k = 0; k < 4; ++k) {
                             const Vec3& a = it->v[k];
                             const Vec3& b = expectedCorners[ci][k];
                             if (!(a.x==b.x && a.y==b.y && a.z==b.z)) { match = false; break; }
                         }
                         if (match) { found = true; break; }
                     }
                     if (!found) { canMerge = false; break; }
                 }

                 if (canMerge) {
                     // Remove the matched child quads and add one parent face quad
                     for (int ci = 0; ci < 4; ++ci) {
                         int childIndex = faceChildren[f][ci];
                         // erase first matching quad (we know one exists)
                         auto &vec = childQuads[childIndex];
                         for (auto it = vec.begin(); it != vec.end(); ++it) {
                             if (it->face != f) continue;
                             bool match = true;
                             for (int k = 0; k < 4; ++k) {
                                 const Vec3& a = it->v[k];
                                 const Vec3& b = expectedCorners[ci][k];
                                 if (!(a.x==b.x && a.y==b.y && a.z==b.z)) { match = false; break; }
                             }
                             if (match) { vec.erase(it); break; }
                         }
                     }
                     // add parent-level quad (covering whole parent face)
                     Quad q;
                     q.face = f;
                     faceCorners(node->bounds, f, q.v);
                     result.push_back(std::move(q));
                 }
             }

             // append all remaining child quads into result
             for (std::size_t ci = 0; ci < 8; ++ci) {
                 for (auto &q : childQuads[ci]) result.push_back(std::move(q));
             }

             return result;
         }

         // Terminal node: produce quads for faces that are external (neighbors unoccupied)
         if (!node->occupied) return result;

         havenextlod=havenextlod||node->depth==maxdepth;
         const AABB& b = node->bounds;
         // faces order used elsewhere: X-,X+,Y-,Y+,Z-,Z+
         for (std::size_t f = 0; f < 6; ++f) {
             // face slab thickness proportional to node size
             const float sx = b.max.x - b.min.x;
             const float sy = b.max.y - b.min.y;
             const float sz = b.max.z - b.min.z;
             const float eps = std::max({sx, sy, sz}) * 1e-6f + 1e-12f;

             AABB faceAABB;
             switch (f) {
             case 0: faceAABB.min={b.min.x-eps,b.min.y,b.min.z}; faceAABB.max={b.min.x+eps,b.max.y,b.max.z}; break;
             case 1: faceAABB.min={b.max.x-eps,b.min.y,b.min.z}; faceAABB.max={b.max.x+eps,b.max.y,b.max.z}; break;
             case 2: faceAABB.min={b.min.x,b.min.y-eps,b.min.z}; faceAABB.max={b.max.x,b.min.y+eps,b.max.z}; break;
             case 3: faceAABB.min={b.min.x,b.max.y-eps,b.min.z}; faceAABB.max={b.max.x,b.max.y+eps,b.max.z}; break;
             case 4: faceAABB.min={b.min.x,b.min.y,b.min.z-eps}; faceAABB.max={b.max.x,b.max.y,b.min.z+eps}; break;
             case 5: faceAABB.min={b.min.x,b.min.y,b.max.z-eps}; faceAABB.max={b.max.x,b.max.y,b.max.z+eps}; break;
             default: faceAABB = AABB{};
             }

             std::vector<const OctreeNode*> neighbors;
             collectIntersecting(node, faceAABB, neighbors);

             bool anyNeighborOccupied = false;
             for (const OctreeNode* nb : neighbors) {
                 if (nb == node) continue;
                 if (nb && nb->occupied) { anyNeighborOccupied = true; break; }
             }
             if (anyNeighborOccupied) continue;

             Quad q;
             q.face = f;
             faceCorners(b, f, q.v);
             result.push_back(std::move(q));
         }

         return result;
     };

     // Get all quads for the whole tree
     std::vector<Quad> quads;
      quads = process(this);

     // Flush quads into global vertex/index buffers with dedup
     using IndexT = typename std::remove_reference<decltype(boundpointsind)>::type::value_type;
     for (const Quad& q : quads) {
         // add 4 verts
         std::size_t ids[4];
         for (int k = 0; k < 4; ++k) ids[k] = addVertexGlobal(q.v[k]);

         // emit two triangles (0,1,2) and (0,2,3)
         auto pushIdx = [&](std::size_t id) {
             boundpointsind.push_back(static_cast<IndexT>(id));
         };
         pushIdx(ids[0]); pushIdx(ids[1]); pushIdx(ids[2]);
         pushIdx(ids[0]); pushIdx(ids[2]); pushIdx(ids[3]);
     }

     return havenextlod;
 }
#endif
void OcclusionOctree::buildBoundGeometryFromLevel(uint8_t fromlevel)
 {
    std::unordered_map<OctreeNode*, bool> havenextlod;
     std::vector<OctreeNode*> havenextlodtoremove;auto olddepth=maxDepth_;
    auto rbuildBoundGeometry = [&](auto&& self, OctreeNode* node, uint8_t level) -> void {
        if (!node) return;

        if (fromlevel == node->depth || node->terminal()) {
            havenextlod[node] =true;// node->buildselfBoundGeometry(level, maxDepth_);
        }
        else {
            for (auto& c : node->children) {
                self(self, c.get(), level );
            }
        }
    };
    //init  havenextlod
rbuildBoundGeometry(rbuildBoundGeometry, root_.get(), fromlevel);

     auto buildBoundGeometrylod = [&]() -> void {

         //build lof 0
        // havenextlodcopy=havenextlod;
        //  havenextlod.clear();
        // rbuildBoundGeometry(rbuildBoundGeometry, root_.get(), fromlevel);
        //  for(auto geomnode:havenextlodcopy)
        for(auto geomnode:havenextlod)
        {
            OctreeNode& n = *geomnode.first;
            auto starti=n.boundpointsind.size();
            n.boundlodcount.push_back(starti);
            geomnode.second = n.buildselfBoundGeometry(fromlevel,maxDepth_);//extract geom
            if(!n.boundpointsind.empty())
            {
                //optimize  mesh
                size_t target_index_count =   4; // Aim to an illusive square
                float target_error = 0.005f;                    // Low error keeps curves intact
                unsigned int options = meshopt_SimplifyLockBorder; // Prevents cracks on chunk edges!

                std::vector<unsigned int> simplified_indices(n.boundpointsind.size());
                std::vector<Vec3> simplified_vertices(n.boundpointsvert.size());

                float result_error = 0.0f;
                size_t new_index_count = meshopt_simplify(
                    simplified_indices.data(),
                    n.boundpointsind.data(), n.boundpointsind.size(),
                    &n.boundpointsvert[0].x, n.boundpointsvert.size(), sizeof(Vec3),
                    target_index_count, target_error, options, &result_error
                    );
                simplified_indices.resize(new_index_count);
                meshopt_optimizeVertexCache(
                    &simplified_indices[starti],
                    &simplified_indices[starti],
                    simplified_indices.size()-starti,
                    n.boundpointsvert.size()
                    );

                // 2. Compact and reorder the vertex buffer in-place, and remap indices
                size_t active_vertex_count = meshopt_optimizeVertexFetch(
                    simplified_vertices.data(),           // destination vertex buffer (can be same as source for in-place)
                    simplified_indices.data(), // index buffer (updated in-place to match new vertex order)
                    simplified_indices.size(), // number of indices
                    n.boundpointsvert.data(),           // source vertex buffer
                    n.boundpointsvert.size(),           // current total vertex count
                    sizeof(Vec3)             // byte stride of a single vertex
                    );

                // 3. Shrink the vertex vector to discard collapsed/unused vertices
                simplified_vertices.resize(active_vertex_count);

                n.boundpointsind=simplified_indices;
                n.boundpointsvert=simplified_vertices;
            }
            n.boundlodcount.push_back(n.boundpointsind.size());
            if (!geomnode.second||starti== n.boundlodcount.back()){
                //no more lod
                auto beststart =n.boundlodcount[n.boundlodcount.size()-2];
                auto bestend = n.boundlodcount.back();
                while(n.boundlodcount.size()<2*(olddepth-fromlevel) ){
                        n.boundlodcount.push_back(beststart); n.boundlodcount.push_back(bestend);
                }
                assert(n.boundlodcount.size()==2*(olddepth-fromlevel));
                havenextlodtoremove.push_back(&n);
            }

        }
        for(auto geomnode:havenextlodtoremove){
            havenextlod.erase(havenextlod.find(geomnode));
        }
        havenextlodtoremove.clear();
    };

     //todo ensure geometries is empty

     if(maxDepth_>fromlevel)   buildBoundGeometrylod();//build lod 0
     bool haveprune=false;
     auto prune = [&](auto&& self, OctreeNode* node, uint8_t ndepth) -> void {

         if(!node->terminal()){
             if(node->depth<ndepth){
                 for (const auto& c : node->children) self(self,c.get(),ndepth);
                 return;
             }

             //to prune

             //debug
             // for (const auto& c : node->children)  if(!c->terminal())
             //         newdepth = node->depth;//fok

             bool alloqp=true;
             for (const auto& c : node->children)if(!c->occupied){ alloqp=false;break;}

             node->occupied = alloqp;
             for (  auto& c : node->children) c = nullptr; //smart pointer deref
             haveprune=true;
         }
     };

     while(maxDepth_-1>fromlevel)//tfor(uint8_t curlod = fromlevel+1; curlod < maxDepth_; ++curlod)
     {
         //prune last level
         uint8_t newdepth=maxDepth_-1; haveprune=false;

         prune(prune,root_.get(),newdepth);
         maxDepth_=newdepth;

         if(!haveprune)//same geometry as last level
         {
             haveprune=haveprune;
         }
         buildBoundGeometrylod();//build lod 0

     }

    prune( prune,root_.get(),maxDepth_-1);
    maxDepth_--;

 }

// Writes the octree to a binary file
bool CompiledOctreeSerializer::saveToFile(const CompiledOctree& octree, const std::string& filepath) {
    std::ofstream out(filepath, std::ios::binary);
    if (!out.is_open()) return false;

    // 1. Write Header
    out.write(reinterpret_cast<const char*>(&MagicHeader), sizeof(MagicHeader));
    out.write(reinterpret_cast<const char*>(&FormatVersion), sizeof(FormatVersion));

    // 2. Write Metadata (Sizes)
    std::uint64_t nodeCount = octree.nodeCount();
    std::uint64_t storageSize = octree.neighborStorage().size();
    out.write(reinterpret_cast<const char*>(&nodeCount), sizeof(nodeCount));
    out.write(reinterpret_cast<const char*>(&storageSize), sizeof(storageSize));

    // 3. Write Nodes (skipping runtime pointers)
    for (std::size_t i = 0; i < nodeCount; ++i) {
        const auto& node = octree.node(static_cast<NodeId>(i));
 //       out.write(reinterpret_cast<const char*>(&node), sizeof(CompiledNode));
        out.write(reinterpret_cast<const char*>(&node.bounds), sizeof(node.bounds));
        out.write(reinterpret_cast<const char*>(node.children.data()), sizeof(node.children));
        out.write(reinterpret_cast<const char*>(node.neighborBegin.data()), sizeof(node.neighborBegin));
        out.write(reinterpret_cast<const char*>(node.neighborCount.data()), sizeof(node.neighborCount));
        out.write(reinterpret_cast<const char*>(&node.occupied), sizeof(node.occupied));

        std::uint64_t iCount = node.boundpointsind.size();
        out.write(reinterpret_cast<const char*>(&iCount), sizeof(iCount));
        for (std::size_t ix = 0; ix < iCount; ++ix)
            out.write(reinterpret_cast<const char*>(&node.boundpointsind[ix]), sizeof(uint));

        iCount = node.boundpointsvert.size();
        out.write(reinterpret_cast<const char*>(&iCount), sizeof(iCount));
        for (std::size_t ix = 0; ix < iCount; ++ix){
            out.write(reinterpret_cast<const char*>(&node.boundpointsvert[ix].x), sizeof(float));
            out.write(reinterpret_cast<const char*>(&node.boundpointsvert[ix].y), sizeof(float));
            out.write(reinterpret_cast<const char*>(&node.boundpointsvert[ix].z), sizeof(float));
        }
        iCount = node.boundlodcount.size();
        out.write(reinterpret_cast<const char*>(&iCount), sizeof(iCount));
        for (std::size_t ix = 0; ix < iCount; ++ix){
            out.write(reinterpret_cast<const char*>(&node.boundlodcount[ix]), sizeof(unsigned int));
        }
    }

    // 4. Write Neighbor Storage
    if (storageSize > 0) {
        out.write(reinterpret_cast<const char*>(octree.neighborStorage().data()),
                  storageSize * sizeof(NodeId));
    }
    out.close();
    return out.good();
}

// Loads the octree from a binary file into an existing instance
// Note: Requires modifying CompiledOctree or adding a friendship to allow data population.
bool CompiledOctreeSerializer::loadFromFile(CompiledOctree& octree, const std::string& filepath) {
    std::ifstream in(filepath, std::ios::binary);
    if (!in.is_open()) return false;

    // 1. Read and verify Header
    std::uint32_t magic = 0;
    std::uint32_t version = 0;
    in.read(reinterpret_cast<char*>(&magic), sizeof(magic));
    in.read(reinterpret_cast<char*>(&version), sizeof(version));

    if (magic != MagicHeader || version != FormatVersion) {
        return false; // Invalid file format or version mismatch
    }

    // 2. Read Metadata
    std::uint64_t nodeCount = 0;
    std::uint64_t iCount = 0;
    std::uint64_t storageSize = 0;
    in.read(reinterpret_cast<char*>(&nodeCount), sizeof(nodeCount));
    in.read(reinterpret_cast<char*>(&storageSize), sizeof(storageSize));

    // 3. Access internal vectors (Assumes Serializer is a 'friend' class of CompiledOctree)
    octree.nodes_.resize(nodeCount);
    octree.neighborStorage_.resize(storageSize);

    // 4. Read and reconstruct Nodes
    for (std::size_t i = 0; i < nodeCount; ++i) {
        auto& node = octree.nodes_[i];
     //     in.read(reinterpret_cast<char*>(&node), sizeof(CompiledNode));
        in.read(reinterpret_cast<char*>(&node.bounds), sizeof(node.bounds));
        in.read(reinterpret_cast<char*>(node.children.data()), sizeof(node.children));
        in.read(reinterpret_cast<char*>(node.neighborBegin.data()), sizeof(node.neighborBegin));
        in.read(reinterpret_cast<char*>(node.neighborCount.data()), sizeof(node.neighborCount));
        in.read(reinterpret_cast<char*>(&node.occupied), sizeof(node.occupied));

        in.read(reinterpret_cast<char*>(&iCount), sizeof(iCount));
         node.boundpointsind.resize(iCount);
        for (std::size_t ix = 0; ix < iCount; ++ix)
            in.read(reinterpret_cast<char*>(&node.boundpointsind[ix]), sizeof(uint));

        in.read(reinterpret_cast<char*>(&iCount), sizeof(iCount));
        node.boundpointsvert.resize(iCount);
        for (std::size_t ix = 0; ix < iCount; ++ix){
            in.read(reinterpret_cast<char*>(&node.boundpointsvert[ix].x), sizeof(float));
            in.read(reinterpret_cast<char*>(&node.boundpointsvert[ix].y), sizeof(float));
            in.read(reinterpret_cast<char*>(&node.boundpointsvert[ix].z), sizeof(float));
        }
        in.read(reinterpret_cast<char*>(&iCount), sizeof(iCount));
        node.boundlodcount.resize(iCount);
        for (std::size_t ix = 0; ix < iCount; ++ix){
            in.read(reinterpret_cast<char*>(&node.boundlodcount[ix]), sizeof(unsigned int));
        }


        //  in.read(reinterpret_cast<char*>(&node.trianglesbounds), sizeof(node.trianglesbounds));
    }

    // 5. Read Neighbor Storage
    if (storageSize > 0) {
        in.read(reinterpret_cast<char*>(octree.neighborStorage_.data()),
                storageSize * sizeof(NodeId));
    }
    in.close();
    return in.good();
}


unsigned int OcclusionOctree::floodFillThenErode(OctreeNode* start, bool erode)
{
    std::queue<OctreeNode*> queue,queueempties;
    std::unordered_set<OctreeNode*> visited;
    std::unordered_set<OctreeNode*> frontierOccupied;
    std::vector<OctreeNode*> region;
    std::vector<OctreeNode*> missed;

    queueempties.push(start);
    visited.insert(start);
    region.push_back(start);

    auto leav=this->leaves();
    std::vector<OctreeNode*> oqps;
    for(auto &l:leav)if(l->occupied)oqps.push_back(l);

    // Flood fill only through unoccupied leaves
    while (!queueempties.empty()) {
        OctreeNode* current = queueempties.front();
        queueempties.pop();

        for (std::size_t face = 0; face < 6; ++face) {
            Axis axis = (face < 2) ? Axis::X : (face < 4) ? Axis::Y : Axis::Z;
            Direction dir = (face % 2 == 0) ? Direction::Negative : Direction::Positive;

            std::vector<const OctreeNode*> neighbors;
            current->getNeighbors(axis, dir, neighbors);

            for (const OctreeNode* n : neighbors) {
                if (!n) continue;

                OctreeNode* ptr = const_cast<OctreeNode*>(n);

                if (visited.count(ptr)) {
                    continue;
                }

                visited.insert(ptr);

                if (ptr->occupied) {
                    // This occupied leaf is the frontier boundary of the region
                    frontierOccupied.insert(ptr);
                    continue;
                }

                // continue flood filling through unoccupied leaves
                queueempties.push(ptr);
                region.push_back(ptr);
            }
        }
    }

    //  return region; // exterior leaves

    // floodfill interior cells
    // seed are neighbors of frontier cells that aren't in region (exteriors cells)
    while(1)
    {
        for (const OctreeNode* oqp : frontierOccupied) {

            for (std::size_t face = 0; face < 6; ++face) {
                Axis axis = (face < 2) ? Axis::X : (face < 4) ? Axis::Y : Axis::Z;
                Direction dir = (face % 2 == 0) ? Direction::Negative : Direction::Positive;

                std::vector<const OctreeNode*> neighbors;
                oqp->getNeighbors(axis, dir, neighbors);

                for (const OctreeNode* oqpn : neighbors) {
                    if (!oqpn) continue;
                    OctreeNode* oqpnptr = const_cast<OctreeNode*>(oqpn);

                    if (visited.count(oqpnptr)) {
                        continue;
                    }

                    queue.push(oqpnptr);
                    visited.insert(oqpnptr);
                    oqpnptr->occupied = true; //fill interior

                    // Flood fill only through unoccupied leaves
                    while (!queue.empty()) {
                        OctreeNode* current = queue.front();
                        queue.pop();

                        for (std::size_t face = 0; face < 6; ++face) {
                            Axis axis = (face < 2) ? Axis::X : (face < 4) ? Axis::Y : Axis::Z;
                            Direction dir = (face % 2 == 0) ? Direction::Negative : Direction::Positive;

                            std::vector<const OctreeNode*> neighbors;
                            current->getNeighbors(axis, dir, neighbors);

                            for (const OctreeNode* n : neighbors) {
                                if (!n) continue;

                                OctreeNode* ptr = const_cast<OctreeNode*>(n);

                                if (visited.count(ptr)) {
                                    continue;
                                }
                                if(ptr->occupied){
                                    missed.push_back(ptr);
                                    //   frontierOccupied.insert(ptr);
                                    continue;
                                }
                                visited.insert(ptr);

                                ptr->occupied = true; //fill interior
                                // continue flood filling through interior occupied leaves
                                queue.push(ptr);

                            }
                        }
                    }

                }

            }
        }
        for(auto ptr:missed)
        {
            //not reached during emptyfill so relaunch it with ptr neighbors as seed;
            frontierOccupied.insert(ptr);
            std::vector<const OctreeNode*> neighborb;
            ptr->getNeighbors( Axis::X, Direction::Negative, neighborb);
            ptr->getNeighbors( Axis::X, Direction::Positive, neighborb);
            ptr->getNeighbors( Axis::Y, Direction::Negative, neighborb);
            ptr->getNeighbors( Axis::Y, Direction::Positive, neighborb);
            ptr->getNeighbors( Axis::Z, Direction::Negative, neighborb);
            ptr->getNeighbors( Axis::Z, Direction::Positive, neighborb);
            for( auto ne :neighborb){

                if(!ne->occupied)
                {
                    auto fok=const_cast<OctreeNode*>(ne);
                    if (visited.count(fok))   continue;
                    queueempties.push(fok);
                    visited.insert(fok);
                    region.push_back(fok);
                }
            }


            // Flood fill only through unoccupied leaves
            while (!queueempties.empty()) {
                OctreeNode* current2 = queueempties.front();
                queueempties.pop();

                for (std::size_t face2 = 0; face2 < 6; ++face2) {
                    Axis axis2 = (face2 < 2) ? Axis::X : (face2 < 4) ? Axis::Y : Axis::Z;
                    Direction dir2 = (face2 % 2 == 0) ? Direction::Negative : Direction::Positive;

                    std::vector<const OctreeNode*> neighborsc;
                    current2->getNeighbors(axis2, dir2, neighborsc);

                    for (const OctreeNode* nc : neighborsc) {
                        if (!nc) continue;

                        OctreeNode* ptr2 = const_cast<OctreeNode*>(nc);

                        if (visited.count(ptr2)) {
                            continue;
                        }
                        if (ptr2->occupied) {
                            // This occupied leaf is the frontier boundary of the region
                            frontierOccupied.insert(ptr2);
                            continue;
                        }
                        visited.insert(ptr2);

                        // continue flood filling through unoccupied leaves
                        queueempties.push(ptr2);
                        region.push_back(ptr2);
                    }
                }
            }
        }
        if(missed.empty())break;
        missed.clear();
    }

    //debug
    if(oqps.size()!=frontierOccupied.size())
        oqps.size();

    // finally erode frontierOccupied

    if(erode){
        std::set<OctreeNode*> cands;
        for ( OctreeNode* oqp : oqps)
        {
            cands.insert(oqp->parent);
            oqp->occupied = false;
        }
        //collapse potential parents
        while(!cands.empty())
        {
            std::set<OctreeNode*> newcands;
            for(auto &collapsecand : cands){
                bool ok=true;
                for(auto &c:collapsecand->children) if(!c->terminal() || c->occupied){ ok = false; break;}
                if(ok)
                {
                    collapsecand->occupied=false;
                    for(auto &c : collapsecand->children) c = nullptr;
                    if(collapsecand->parent) newcands.insert(collapsecand->parent);
                }
            }
            cands = newcands;
        }
    }
    return region.size();
}
/*
unsigned int OcclusionOctree::floodFillThenErode(OctreeNode* start)
{
    if (!start) return 0;

    auto leav = this->leaves();

    // 1. Gather the initial shell strictly to erase it later
    std::vector<OctreeNode*> originalOccupied;
    for (auto& l : leav) {
        if (l->occupied) originalOccupied.push_back(l);
    }

    std::unordered_set<OctreeNode*> exteriorCells;
    std::queue<OctreeNode*> queueEmpties;

    // 2. MULTI-SEED INITIALIZATION: Find all un-occluded boundary leaves
    // We treat the absolute outer skin of the Octree as the definitive source of "outside world"
    for (auto& leaf : leav) {
        if (leaf->occupied) continue;

        // Check if this empty leaf touches the absolute boundary of the Octree volume
        bool touchesWorldBorder = false;
        for (std::size_t face = 0; face < 6; ++face) {
            Axis axis = (face < 2) ? Axis::X : (face < 4) ? Axis::Y : Axis::Z;
            Direction dir = (face % 2 == 0) ? Direction::Negative : Direction::Positive;

            std::vector<const OctreeNode*> neighbors;
            leaf->getNeighbors(axis, dir, neighbors);

            if (neighbors.empty()) { // No neighbor means it's the edge of the world
                touchesWorldBorder = true;
                break;
            }
        }

        // If it's on the border, or it's our explicit camera start node, it's guaranteed Exterior
        if (touchesWorldBorder || leaf == start) {
            exteriorCells.insert(leaf);
            queueEmpties.push(leaf);
        }
    }

    // 3. Flood fill the exterior through empty space only
    while (!queueEmpties.empty()) {
        OctreeNode* current = queueEmpties.front();
        queueEmpties.pop();

        for (std::size_t face = 0; face < 6; ++face) {
            Axis axis = (face < 2) ? Axis::X : (face < 4) ? Axis::Y : Axis::Z;
            Direction dir = (face % 2 == 0) ? Direction::Negative : Direction::Positive;

            std::vector<const OctreeNode*> neighbors;
            current->getNeighbors(axis, dir, neighbors);

            for (const OctreeNode* n : neighbors) {
                if (!n) continue;
                OctreeNode* ptr = const_cast<OctreeNode*>(n);

                if (ptr->occupied || exteriorCells.count(ptr)) continue;

                exteriorCells.insert(ptr);
                queueEmpties.push(ptr);
            }
        }
    }

    // 4. SOLIDIFICATION: Every air node not reached by the exterior flood fill
    // is a true inner cavity of an object. We fill it.
    for (auto& leaf : leav) {
        if (!leaf->occupied && exteriorCells.count(leaf) == 0) {
            leaf->occupied = true;
        }
    }

    // 5. THE CRITICAL STEP FOR YOUR PIPELINE: Complete Erase of Original Shell
    // We completely empty out the initial conservative shell, leaving ONLY
    // the newly solidified interior core cores.
    for (OctreeNode* shellNode : originalOccupied) {
        shellNode->occupied = false;
    }

    return static_cast<unsigned int>(exteriorCells.size());
}
*/

CompiledGraph* CompiledGraph::build(const CompiledOctree& refoctree, const GraphNode& graph) {
    CompiledGraph* compiledGraph = new CompiledGraph();
    // node to nodeid map
    std::unordered_map<const GraphNode*, GraphNodeId> nodeMapping;
    // portal to portalId map: avoid to treat a portal 2 times
    std::unordered_map<const Portal*, PortalId> portalMapping;

    // Linearize graph nodes
    for(auto &currentNode:graph.children)
    {
        assert(currentNode->links.size()<MAX_PORTAL_PER_GRAPHNODE);
        GraphNodeId newId = static_cast<GraphNodeId>(compiledGraph->nodes_.size());
        nodeMapping[currentNode.get()] = newId;

        CompiledGraphNode compiledNode;
        compiledNode.bounds = currentNode->bounds;

        //nodepointers and portalpointers setted after an id have been given to them
        compiledGraph->nodes_.push_back(std::move(compiledNode));
    }
    // adjacents nodes and portals
    for (auto& [sourceNode, compiledId] : nodeMapping) {
        CompiledGraphNode& targetNode = compiledGraph->nodes_[compiledId];

        assert(sourceNode->links.size()<MAX_PORTAL_PER_GRAPHNODE);
        for (const Portal* portal : sourceNode->links) {
            if (!portal) continue;

            PortalId targetPortalId;
            auto it = portalMapping.find(portal);

            if (it == portalMapping.end()) {
                // not processed portal
                targetPortalId = static_cast<PortalId>(compiledGraph->portals_.size());
                portalMapping[portal] = targetPortalId;

                CompiledPortal compiledPortal;
                compiledPortal.bounds = portal->bounds;
                compiledPortal.boundpointsvert = portal->portalGeometryVertices;
                compiledPortal.boundpointsind = portal->portalGeometryIndices;
                compiledPortal.bounds = portal->bounds;

                // get linked cells ids via the nodeMapping
                compiledPortal.link[0] = nodeMapping.count(portal->links[0]) ? nodeMapping[portal->links[0]] : InvalidGraphNode;
                compiledPortal.link[1] = nodeMapping.count(portal->links[1]) ? nodeMapping[portal->links[1]] : InvalidGraphNode;

                compiledGraph->portals_.push_back(std::move(compiledPortal));
            } else {
                // Le portail a déjà été compilé par le nœud voisin
                targetPortalId = it->second;
            }

            // add portal to current node
            targetNode.portalpointers.push_back(targetPortalId);

            assert(targetNode.portalpointers.size()<MAX_PORTAL_PER_GRAPHNODE);
        }
        auto findCompiled=[&](auto &&self, const OctreeNode& tofind, const CompiledNode&ocnode, const NodeId&ocnodeid)->NodeId
        {
            if(tofind.bounds.min == ocnode.bounds.min && tofind.bounds.max == ocnode.bounds.max)
                return ocnodeid;
            if(ocnode.children[0] != InvalidNode)
                for( auto & nodei : ocnode.children)
                {
                    auto node = refoctree.node(nodei);
                    if(node.bounds.contains(tofind.bounds))
                    {
                        NodeId d = self(self,tofind,node,nodei);
                        if(d != InvalidNode) return d;
                    }
                }
            return InvalidNode;
        };


        targetNode.gridDims[0]=sourceNode->griddims[0];
        targetNode.gridDims[1]=sourceNode->griddims[1];
        targetNode.gridDims[2]=sourceNode->griddims[2];
        // for( auto &ocnode: sourceNode->octNodes)
        // {
        //     //find compiled ocnodes representing
        //     NodeId c=findCompiled(findCompiled,*ocnode,refoctree.node(0),0);
        //     if(c==InvalidNode) std::cerr<<"GraphBuild: node referenced in graph not found in compiled Octree"<<std::endl;
        //     else targetNode.octNodes.push_back(c);
        // }
        targetNode.octGrid.resize(sourceNode->octGrid.size());
        auto targetgridit=targetNode.octGrid.begin();
        for( auto &ocnode: sourceNode->octGrid)
        {
            if(ocnode==nullptr){*targetgridit++=InvalidNode; continue;}
            //find compiled ocnodes representing
            NodeId c=findCompiled(findCompiled,*ocnode,refoctree.node(0),0);
            if(c==InvalidNode) std::cerr<<"GraphBuild: node referenced in graph not found in compiled Octree"<<std::endl;
            else *targetgridit++=c;
        }
    }
    ///validate built
    int portalid=0;
    for(auto &p:compiledGraph->portals_){
        auto cell=compiledGraph->cell(p.link[0]);
        auto ok=false;
        for(auto cellp:cell.portalpointers){
            if(cellp==portalid)ok=true;
        }
        if(!ok){
            std::cerr<<"portal "<<portalid<< "not found in cell"<<p.link[0]<<std::endl;
        }
        portalid++;
    }


    return compiledGraph;
}

bool CompiledGraphSerializer::saveToFile(const CompiledGraph& graph, const std::string& filename) {
    std::ofstream out(filename, std::ios::binary);
    if (!out.is_open()) {
        std::cerr << "[Serializer] Impossible d'ouvrir le fichier en écriture : " << filename << std::endl;
        return false;
    }

    out.write(reinterpret_cast<const char*>(&CompiledGraphSerializer::MagicHeader), sizeof(CompiledGraphSerializer::MagicHeader));
    out.write(reinterpret_cast<const char*>(&CompiledGraphSerializer::FormatVersion), sizeof(CompiledGraphSerializer::FormatVersion));

    // 2. Sérialisation des Nœuds
    std::size_t nodeCount = graph.nodes_.size();
    out.write(reinterpret_cast<const char*>(&nodeCount), sizeof(nodeCount));

    for (const auto& node : graph.nodes_) {
        // Propriété triviale (AABB)
        out.write(reinterpret_cast<const char*>(&node.bounds), sizeof(node.bounds));

        // Vecteur : nodepointers
        // std::size_t sizeNodePtrs = node.octNodes.size();
        // out.write(reinterpret_cast<const char*>(&sizeNodePtrs), sizeof(sizeNodePtrs));
        // if (sizeNodePtrs > 0) {
        //     out.write(reinterpret_cast<const char*>(node.octNodes.data()), sizeNodePtrs * sizeof(NodeId));
        // }
        out.write(reinterpret_cast<const char*>(&node.gridDims[0]), sizeof(node.gridDims[0]));
        out.write(reinterpret_cast<const char*>(&node.gridDims[1]), sizeof(node.gridDims[0]));
        out.write(reinterpret_cast<const char*>(&node.gridDims[2]), sizeof(node.gridDims[0]));
        if(node.octGrid.size()>0)
            out.write(reinterpret_cast<const char*>(node.octGrid.data()), node.octGrid.size() * sizeof(NodeId));

        // Vecteur : portalpointers
        std::size_t sizePortalPtrs = node.portalpointers.size();
        assert(node.portalpointers.size()<MAX_PORTAL_PER_GRAPHNODE);
        out.write(reinterpret_cast<const char*>(&sizePortalPtrs), sizeof(sizePortalPtrs));
        if (sizePortalPtrs > 0) {
            out.write(reinterpret_cast<const char*>(node.portalpointers.data()), sizePortalPtrs * sizeof(PortalId));
        }
    }

    // 3. Sérialisation des Portails
    std::size_t portalCount = graph.portals_.size();
    out.write(reinterpret_cast<const char*>(&portalCount), sizeof(portalCount));

    for (const auto& portal : graph.portals_) {
        // Propriétés triviales (AABB, std::array)
        out.write(reinterpret_cast<const char*>(&portal.bounds), sizeof(portal.bounds));
        out.write(reinterpret_cast<const char*>(&portal.link), sizeof(portal.link));

        // Vecteur : boundpointsvert
        std::size_t sizeVerts = portal.boundpointsvert.size();
        out.write(reinterpret_cast<const char*>(&sizeVerts), sizeof(sizeVerts));
        if (sizeVerts > 0) {
            out.write(reinterpret_cast<const char*>(portal.boundpointsvert.data()), sizeVerts * sizeof(Vec3));
        }

        // Vecteur : boundpointsind
        std::size_t sizeInds = portal.boundpointsind.size();
        out.write(reinterpret_cast<const char*>(&sizeInds), sizeof(sizeInds));
        if (sizeInds > 0) {
            out.write(reinterpret_cast<const char*>(portal.boundpointsind.data()), sizeInds * sizeof(uint));
        }
    }

    return true;
}

bool CompiledGraphSerializer::loadFromFile(CompiledGraph& graph, const std::string& filename) {
    std::ifstream in(filename, std::ios::binary);
    if (!in.is_open()) {
        std::cerr << "[Serializer] Impossible d'ouvrir le fichier en lecture : " << filename << std::endl;
        return false;
    }

    // 1. Vérification du Magic Number
    uint32_t magic = 0, version = 0;
    in.read(reinterpret_cast<char*>(&magic), sizeof(magic));
    in.read(reinterpret_cast<char*>(&version), sizeof(version));

    if (magic != MagicHeader || version != FormatVersion) {
        std::cerr << "[Serializer] Magic number or version: magic = " <<magic<<" version = "<<version<<std::endl;
        return false; // Invalid file format or version mismatch
    }

    // 2. Désérialisation des Nœuds
    std::size_t nodeCount = 0;
    in.read(reinterpret_cast<char*>(&nodeCount), sizeof(nodeCount));
    graph.nodes_.resize(nodeCount);

    for (std::size_t i = 0; i < nodeCount; ++i) {
        auto& node = graph.nodes_[i];

        // Propriété triviale (AABB)
        in.read(reinterpret_cast<char*>(&node.bounds), sizeof(node.bounds));

        // Vecteur : octNodes
        //std::size_t sizeNodePtrs = 0;
        //in.read(reinterpret_cast<char*>(&sizeNodePtrs), sizeof(sizeNodePtrs));
        // node.octNodes.resize(sizeNodePtrs);
        // if (sizeNodePtrs > 0) {
        //     in.read(reinterpret_cast<char*>(node.octNodes.data()), sizeNodePtrs * sizeof(NodeId));
        // }
        in.read(reinterpret_cast<char*>(&node.gridDims[0]), sizeof(node.gridDims[0]));
        in.read(reinterpret_cast<char*>(&node.gridDims[1]), sizeof(node.gridDims[1]));
        in.read(reinterpret_cast<char*>(&node.gridDims[2]), sizeof(node.gridDims[2]));
        node.octGrid.resize(node.gridDims[0]*node.gridDims[1]*node.gridDims[2]);
        if ( node.octGrid.size() > 0) {
            in.read(reinterpret_cast<char*>(node.octGrid.data()), node.octGrid.size() * sizeof(NodeId));
        }
        // Vecteur : portalpointers
        std::size_t sizePortalPtrs = 0;
        in.read(reinterpret_cast<char*>(&sizePortalPtrs), sizeof(sizePortalPtrs));
        node.portalpointers.resize(sizePortalPtrs);
        if (sizePortalPtrs > 0) {
            in.read(reinterpret_cast<char*>(node.portalpointers.data()), sizePortalPtrs * sizeof(PortalId));
        }
    }

    // 3. Désérialisation des Portails
    std::size_t portalCount = 0;
    in.read(reinterpret_cast<char*>(&portalCount), sizeof(portalCount));
    graph.portals_.resize(portalCount);

    for (std::size_t i = 0; i < portalCount; ++i) {
        auto& portal = graph.portals_[i];

        // Propriétés triviales (AABB, std::array)
        in.read(reinterpret_cast<char*>(&portal.bounds), sizeof(portal.bounds));
        in.read(reinterpret_cast<char*>(&portal.link), sizeof(portal.link));

        // Vecteur : boundpointsvert
        std::size_t sizeVerts = 0;
        in.read(reinterpret_cast<char*>(&sizeVerts), sizeof(sizeVerts));
        portal.boundpointsvert.resize(sizeVerts);
        if (sizeVerts > 0) {
            in.read(reinterpret_cast<char*>(portal.boundpointsvert.data()), sizeVerts * sizeof(Vec3));
        }

        // Vecteur : boundpointsind
        std::size_t sizeInds = 0;
        in.read(reinterpret_cast<char*>(&sizeInds), sizeof(sizeInds));
        portal.boundpointsind.resize(sizeInds);
        if (sizeInds > 0) {
            in.read(reinterpret_cast<char*>(portal.boundpointsind.data()), sizeInds * sizeof(uint));
        }
    }

    return true;
}
