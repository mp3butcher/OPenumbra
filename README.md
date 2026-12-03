# OPenumbra
OPenumbra is a C++17 library for building 3D visibility data and performing software occlusion culling. The octree is the core spatial representation used for visibility traversal that can be used alone via **Octree occlusion culling**. An optional portal/cell structure can be generated from that octree to group its nodes into connected regions and accelerate traversal via **Portal/cell occlusion culling**;

OPenumbra is engine-agnostic: it does not load scene files or extract geometry for you. Integrate it with your engine by converting your scene geometry to triangles and passing those triangles to the library.

The rasterization backend is [mp3butcher/MaskedOcclusionCulling](https://github.com/mp3butcher/MaskedOcclusionCulling), fetched by CMake at a pinned revision. This is a patched fork of Intel's MaskedOcclusionCulling project and adds a 1-bit portal buffer used for portal visibility tests. The fork is active; it is not the archived Intel upstream project.

## Features

### Octree occlusion culling

- Build an adaptive octree from triangles and mark occupied cells.
- Flood-fill unoccupied space and erode the result to ensure conservative occlusion culling.
- Generate octree geometry and Level Of Detail to lever software rasterizer as geometry gets far to the camera.
- Compile the tree into a compact representation.
- Traverse cells from a viewpoint, select level of detail, and rasterize generated geometry into a hierarchical depth buffer.
- Save and load compiled octree data.

Use octree-only occlusion culling for scenes that are suitable for spatial octree traversal, such as outdoor scenes:

```cpp
auto result = rasterizer.renderFrontToBack(compiledOctree, viewpoint);
```

### Portal/cell occlusion culling

- Generate a hierarchical cell graph from a solidified octree. Coalescent exterior regions are grouped into cells, with portals linking adjacent cells using a Watershed algorithm optimized for Manhattan distance
- Compile cell and portal data for traversal alongside the octree.
- Test octree geometry bounds against the backend's 1-bit portal buffer to restrict drawing of geometries not visible through a cell portals.
- Rasterize octree geometry within visible cells front-to-back, using the same software occlusion-culling backend.
- Serialize compiled graph data.

Use the octree together with its compiled portal/cell graph for indoor or outdoor scenes where region connectivity should restrict traversal:

```cpp
auto result = rasterizer.renderFrontToBack(compiledGraph, compiledOctree, viewpoint);
```

The portal/cell approach uses the octree geometry and connectivity data together, while octree-only traversal is appropriate when no portal/cell graph is needed.

## Engine integration: generate portal/cell data

The engine-specific part is extracting scene triangles and obtaining scene bounds. Once you have those, the following illustrates a typical portal/cell generation and serialization flow:

```cpp
#include <openu/Octree.hpp>

// Engine-dependent: extract triangles from your geometry representation.
// and add in OcclusionOctree ocbuilder.tree with insertTriangle
std::cout << "Building Octree from " << sceneFile << std::endl;
OctreeBuilder ocbuilder(
    {{scene.bounds.min.x, scene.bounds.min.y, scene.bounds.min.z},
    {scene.bounds.max.x, scene.bounds.max.y, scene.bounds.max.z}},
    octreemaxdepth);
ocbuilder.generateOctreeFromScene(scene);

//sample seed at scene.bound.min (must not be in solid space) 
auto seed = ocbuilder.tree->locate(scene.bounds.min);

// The remaining generation and compilation steps are engine-independent.
if (seed->occupied) {
    std::cerr << "seed is occupied" << std::endl;
    return -1;
}

std::cout << "floodFillThenErode Octree" << std::endl;
std::cout << "floodFillThenErode floodfill empty cells count: "
          << ocbuilder.tree->floodFillThenErode(seed) << std::endl;

std::cout << "building Octree geometry" << std::endl;
ocbuilder.tree->buildBoundGeometryFromLevel(octreemaxdepth - lodcount);

std::cout << "BuildPortals Octree" << std::endl;
openu::GraphNode* graph = new openu::GraphNode(nullptr);
ocbuilder.tree->root()->generateOptimizedGraph(
    graph, octreemaxdepth - lodcount);

std::cout << "Compiling Octree" << std::endl;
auto compiled = ocbuilder.tree->compile();

std::cout << "Compiling Graph" << std::endl;
auto compiledGraph = openu::CompiledGraph::build(*compiled, *graph);

std::cout << "serializing Octree to " << outFile << std::endl;
openu::CompiledOctreeSerializer serializer;
serializer.saveToFile(*compiled, outFile);

std::cout << "serializing Graph to " << outFile << "g" << std::endl;
openu::CompiledGraphSerializer graphSerializer;
graphSerializer.saveToFile(*compiledGraph, outFile + "g");
```

## Engine integration: load and render data

Load the serialized octree and graph, then provide view and projection matrices to the rasterizer. The matrix values are engine-dependent; populate `projectionMatrix` and `viewMatrix` using your engine's camera matrices.

```cpp
#include <openu/OctreeRasterizer.hpp>

openu::CompiledOctreeSerializer octreeSerializer;
openu::CompiledOctree compiledOctree;
octreeSerializer.loadFromFile(compiledOctree, pvsFile);

openu::CompiledGraphSerializer graphSerializer;
openu::CompiledGraph compiledGraph;
graphSerializer.loadFromFile(compiledGraph, pvsFile + "g");

openu::ViewPoint viewpoint;

//projectionMatrix and viewMatrix from your engine
for (short i = 0; i < 4; ++i) {
    for (short j = 0; j < 4; ++j) {
        viewpoint.projection.m[j + 4 * i] = projectionMatrix[i][j];
        viewpoint.view.m[j + 4 * i] = viewMatrix[i][j];
    }
}

// Octree-only traversal:
auto octreeResult = rasterizer.renderFrontToBack(compiledOctree, viewpoint);

// Portal/cell traversal:
auto portalCellResult = rasterizer.renderFrontToBack(
    compiledGraph, compiledOctree, viewpoint);
```

Use `rasterizer.maskedOcclusionCulling().TestRect(...)` with an object's projected geometry AABB to determine whether it should be drawn. Test after rendering visibility for the current viewpoint.

## Build and tests

Requirements: CMake 3.16 or newer and a C++17 compiler. CMake fetches the pinned MaskedOcclusionCulling fork with `FetchContent`.

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

The tests are the relevant executable examples for validating the library. OPenumbra requires integration with a pecular 3d technology as it relies on a software rasterizer. 

## Library overview

Public headers are under `include/openu/`:

- `Octree.hpp` defines the octree, compiled octree, cell/portal graph, and serializers.
- `OctreeRasterizer.hpp` defines viewpoint data, octree rasterization, front-to-back traversal, and portal/cell rendering.

`OctreeRasterizer` uses the MaskedOcclusionCulling backend. Framebuffer dimensions must be non-zero, with width divisible by 8 and height divisible by 4.

## License

OPenumbra is licensed under the GNU Affero General Public License, version 3; see [LICENSE](LICENSE). The MaskedOcclusionCulling fork is licensed under Apache License 2.0; see the [fork repository](https://github.com/mp3butcher/MaskedOcclusionCulling) for its license and source history.
