#include <cassert>
#include <iostream>
#include <vector>
#include "openu/Octree.hpp"

using namespace openu;

namespace {

void testCompiledSerialization() {

    std::cerr<<" create octree"<<std::endl;
    OcclusionOctree tree({{-10, -10, -10}, {10, 10, 10}},8, 0);
    tree.insert(Triangle{{-1.8f, -8.8f, -5.2f}, {.8f, -8.8f, -5.2f}, {0, 8.8f, -10.2f}});
    tree.insert(Triangle{{5.7f, 1.7f, -1.3f}, {.7f, 7.7f, -1.3f}, {0, -8.7f, -1.3f}});
    //  tree.insert(Triangle{{15.7f, -10.7f, -1.3f}, {.7f, -70.7f, 1.3f}, {0, -8.7f, 10.3f}});

    std::vector<Triangle> tris;
    tree.insert(Triangle{{ 0.0,  0.5, -5.0},{-0.5, -0.5, -5.0},{ 0.5, -0.5, -5.0}});
    tree.insert(Triangle{{ 0.0,  0.5, -2.0},{-0.5, -0.5, -2.0} ,{ 0.5, -0.5, -2.0}});

    tris.push_back(Triangle{{ 0.0,  0.5, -5.0},{-0.5, -0.5, -5.0},{ 0.5, -0.5, -5.0}});
    tris.push_back(Triangle{{ 0.0,  0.5, -2.0},{-0.5, -0.5, -2.0} ,{ 0.5, -0.5, -2.0}});
    std::cerr<<tree.leaves().size()<<std::endl;

    std::cerr<<" compiling octree"<<std::endl;
    CompiledOctree &compiled = *tree.compile();

    std::cerr<<" compiled octree"<<std::endl;
    // assert(compiled.nodeCount() == tree.leaves().size());
    assert(compiled.locate({-0.080155, 0.07, 0.0656662}) != InvalidNode);

    CompiledOctree compilednminus;
    compilednminus.buildLevelDown(compiled);

    CompiledOctreeSerializer ser;
    ser.saveToFile(compiled,"octrecompiled.db");

    CompiledOctree compiledread;
    ser.loadFromFile(compiledread,"octrecompiled.db");
    assert(compiled.nodeCount() == compiledread.nodeCount());

}

}

int main() {
    testCompiledSerialization();
    std::cout << "Compiled Octree Serialization tests passed\n";
    return 0;
}
