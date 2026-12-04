#include <cassert>
#include <iostream>
#include <stdexcept>
#include <unordered_set>
#include <vector>
#include "openu/Octree.hpp"
#include "openu/OctreeRasterizer.hpp"
#include "MaskedOcclusionCulling.h"
#include <float.h>
#include <fstream>

using namespace openu;

static void TonemapDepth(const float *depth, unsigned char *image, int w, int h)
{
    // Find min/max values of depth
    float minW = FLT_MAX, maxW = -FLT_MAX;
    for (int i = 0; i < w*h; ++i)
    {
        if (depth[i] > 0.0f)
        {
            minW = std::min(minW, depth[i]);
            maxW = std::max(maxW, depth[i]);
        }
    }

    float range = maxW - minW;

    // Tonemapping
    for (int i = 0; i < w*h; ++i)
    {
        int intensity = 0;
        
        if (depth[i] > 0.0f)
        {
            //Security: for tiny range set intensity to 128
            if (range < 1e-6f)
            {
                intensity = 128; // Grey
            }
            else
            {
                intensity = static_cast<int>(223.0f * (depth[i] - minW) / range + 32.0f);
            }
        }
            
        image[i * 3 + 0] = static_cast<unsigned char>(intensity);
        image[i * 3 + 1] = static_cast<unsigned char>(intensity);
        image[i * 3 + 2] = static_cast<unsigned char>(intensity);
    }
}

#pragma pack(push, 1)
struct BMPHeader {
    // Header (14 bytes)
    uint16_t fileType{0x4D42};  // "BM" in ASCII
    uint32_t fileSize{0};       // total size in byte
    uint16_t reserved1{0};
    uint16_t reserved2{0};
    uint32_t offsetData{54};    // first pixel position (14 + 40 header bytes)

    // Image header (40 bytes - DIB Header)
    uint32_t size{40};          // header size
    int32_t  width{0};          // image width
    int32_t  height{0};         // image height
    uint16_t planes{1};         // always 1
    uint16_t bitCount{24};      // 24 bits per pixel (RGB)
    uint32_t compression{0};    // 0 = no compression
    uint32_t sizeImage{0};      // pixel data size (0 if no compression)
    int32_t  xPixelsPerMeter{0};
    int32_t  yPixelsPerMeter{0};
    uint32_t colorsUsed{0};
    uint32_t colorsImportant{0};
};
#pragma pack(pop)

bool saveBitmap(const std::string& filename, const char* pixelData, int32_t width, int32_t height) {
    // compute padding (each line in BMP is a multiple of 4 bytes)
    int rowSize = (width * 3 + 3) & ~3;
    int paddingSize = rowSize - (width * 3);
    uint32_t dataSize = rowSize * height;
    // header configuration
    BMPHeader header;
    header.width = width;
    header.height = height;
    header.fileSize = sizeof(BMPHeader) + dataSize;
    header.sizeImage = dataSize;

    // write binary file
    std::ofstream file(filename, std::ios::binary);
    if (!file) return false;

    // write header
    file.write(reinterpret_cast<const char*>(&header), sizeof(header));

    // write pixels line by line to manage padding
    char paddingBytes[3] = {0, 0, 0};
    for (int y = 0; y < height; ++y) {
        const char* rowPtr = pixelData + (y * width * 3);
        
        // write pixels (BMP store pixels in BGR format)
        file.write(rowPtr, width * 3);
        
        // write padding if necessary
        if (paddingSize > 0) {
            file.write(paddingBytes, paddingSize);
        }
    }

    return true;
}

openu::ClipVertex transform(const Vec3& p, const Mat4& m) {
    return {
        m.m[0]*p.x + m.m[4]*p.y + m.m[8]*p.z + m.m[12],
        m.m[1]*p.x + m.m[5]*p.y + m.m[9]*p.z + m.m[13],
        m.m[2]*p.x + m.m[6]*p.y + m.m[10]*p.z + m.m[14],
        m.m[3]*p.x + m.m[7]*p.y + m.m[11]*p.z + m.m[15]
    };
}

namespace {

ViewPoint makeViewFromProjView(const float legacy[16],const float viewmatrix[16]) {
    ViewPoint view{};
    view.view = Mat4::identity();
    view.projection.m[0] = legacy[0]; view.projection.m[1] = legacy[1]; view.projection.m[2] = legacy[2]; view.projection.m[3] = legacy[3];
    view.projection.m[4] = legacy[4]; view.projection.m[5] = legacy[5]; view.projection.m[6] = legacy[6]; view.projection.m[7] = legacy[7];
    view.projection.m[8] = legacy[8]; view.projection.m[9] = legacy[9]; view.projection.m[10] = legacy[10]; view.projection.m[11] = legacy[11];
    view.projection.m[12] = legacy[12]; view.projection.m[13] = legacy[13]; view.projection.m[14] = legacy[14]; view.projection.m[15] = legacy[15];

    view.view.m[0] = viewmatrix[0]; view.view.m[1] = viewmatrix[1]; view.view.m[2] = viewmatrix[2]; view.view.m[3] = viewmatrix[3];
    view.view.m[4] = viewmatrix[4]; view.view.m[5] = viewmatrix[5]; view.view.m[6] = viewmatrix[6]; view.view.m[7] = viewmatrix[7];
    view.view.m[8] = viewmatrix[8]; view.view.m[9] = viewmatrix[9]; view.view.m[10] = viewmatrix[10]; view.view.m[11] = viewmatrix[11];
    view.view.m[12] = viewmatrix[12]; view.view.m[13] = viewmatrix[13]; view.view.m[14] = viewmatrix[14]; view.view.m[15] = viewmatrix[15];
    return view;
}

void testCompiledTraversal()
{
    CompiledOctreeSerializer ser;
    CompiledOctree compiled;
    ser.loadFromFile(compiled, "octrecompiled.db");

    OctreeRasterizer rasterizer(256, 256);
    rasterizer.maskedOcclusionCulling().ClearBuffer();
    MaskedOcclusionCulling::Implementation implementation = rasterizer.maskedOcclusionCulling()
                                                                .GetImplementation();
    switch (implementation) {
    case MaskedOcclusionCulling::SSE2:
        printf("Using SSE2 version\n");
        break;
    case MaskedOcclusionCulling::SSE41:
        printf("Using SSE41 version\n");
        break;
    case MaskedOcclusionCulling::AVX2:
        printf("Using AVX2 version\n");
        break;
    case MaskedOcclusionCulling::AVX512:
        printf("Using AVX-512 version\n");
        break;
    }

    const float projection[16] = {2.414, 0, 0, 0, 0, 2.414, 0, 0, 0, 0, -1.02, -1, 0, 0, -0.202, 0};
    const float viewmat[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    const ViewPoint view = makeViewFromProjView(projection, viewmat);

    const auto first = rasterizer.visibleCells(compiled, view);
    const auto second = rasterizer.visibleCells(compiled, view);
    assert(first.size() == second.size());
    assert(!first.empty());

    std::cout << first.size() << " visible nodes" << std::endl;

    std::cout << " renderfronttoback" << std::endl;
    rasterizer.renderFrontToBack(compiled, view);

    std::vector<float> depth(rasterizer.width_ * rasterizer.height_);
    rasterizer.maskedOcclusionCulling().ComputePixelDepthBuffer(depth.data(), false);

    assert(depth.size() == 256u * 256u);
    unsigned char udepth[256 * 256 * 3];
    //moc_->ClearBuffer();
    const Mat4 clip = view.worldToClip();
    std::array<openu::ClipVertex, 3> vertices{};

    const unsigned boxIndices[] = {0, 1, 2};

    std::array<openu::ClipVertex, 8> tbox;
    openu::Vec3 box[] = {{0.0, 0.5, -5.0},
                         {-0.5, -0.5, -5.0},
                         {0.5, -0.5, -5.0},
                         {0.5, -0.5, -5.0},
                         {0.0, 0.5, -5.0},
                         {-0.5, -0.5, -5.0},
                         {0.5, -0.5, -5.0},
                         {0.5, -0.5, -5.0}};

    for (int i = 0; i < 8; ++i)
        tbox[i] = transform(box[i], clip);
    assert(rasterizer.testBox(tbox) == false);

    TonemapDepth(depth.data(), &udepth[0], 256, 256);
    unsigned char *dp = &udepth[0];

    if (saveBitmap("output.bmp", (const char *) udepth, 256, 256))
        std::cout << "output.bmp write successfull" << std::endl;
     else
        std::cerr << "Error writing output.bmp" << std::endl;

    ///test portal drawing
    std::vector<Vec3> tris = {{0.0, 5 * 0.5, -5.0},
                              {-5 * 0.5, -5 * 0.5, -5.0},
                              {5 * 0.5, -5 * 0.5, -5.0}};
    const unsigned triIndices[] = {0, 1, 2};
    MaskedOcclusionCulling::VertexLayout SoAVertexLayout(12, 4, 8);
    rasterizer.maskedOcclusionCulling().RenderTrianglesToPortalBuffer(
       &tris[0].x,
       triIndices,
       1,
       clip.m,
       MaskedOcclusionCulling::BACKFACE_NONE, //CCW,
       MaskedOcclusionCulling::CLIP_PLANE_ALL,
       nullptr,
       SoAVertexLayout);

    ///test TestRectAgainstPortalBuffer
    std::vector<float> rect = {{0.25, 0.5, 0.25, 0.4}};

    assert(!rasterizer.maskedOcclusionCulling().TestRectAgainstPortalBuffer(rect[0], rect[1], rect[2], rect[3]));
    assert(rasterizer.maskedOcclusionCulling().TestRectAgainstPortalBuffer(rect[0], rect[1], rect[2], 0.5));

    unsigned char portalrgb[256 * 256 * 3];
    unsigned char portalbuffer[256 * 256];

    rasterizer.maskedOcclusionCulling().ComputePixelPortalBuffer(portalbuffer, false);
    unsigned char *bmpptr = portalrgb;
    for (auto p : portalbuffer) {
        *bmpptr++ = p; *bmpptr++ = p;  *bmpptr++ = p;
    }
    //
    // Sauvegarde de l'image
    if (saveBitmap("outputportal.bmp", (const char *) portalrgb, 256, 256))
        std::cout << "outputportal.bmp write successfull" << std::endl;
    else
        std::cerr << "Error writing outputportal.bmp" << std::endl;

}

void testResolutionValidation() {
    bool rejected = false;
    try { OctreeRasterizer invalid(255, 256); } catch (const std::invalid_argument&) { rejected = true; }
    assert(rejected);
}
}

int main() {
    testResolutionValidation();
    testCompiledTraversal();
    std::cout << "Compiled OctreeRasterizer tests passed\n";
    return 0;
}
