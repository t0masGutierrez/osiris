// Standalone check of the single precision 3D position update.
// The shader uses the same contraction setting as the GNU production build.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

extern void position_reference(int, const float *, const float *, float *, int32_t *);

static NSString *const source =
    @"#include <metal_stdlib>\n"
    "using namespace metal;\n"
    "#pragma clang fp contract(on)\n"
    "kernel void move3d(device const float *x [[buffer(0)]],\n"
    "                   device const float *p [[buffer(1)]],\n"
    "                   device float *y [[buffer(2)]],\n"
    "                   device int *shift [[buffer(3)]],\n"
    "                   uint i [[thread_position_in_grid]]) {\n"
    "  uint j=3*i;\n"
    "  float g=1.0f/precise::sqrt(((1.0f+p[j]*p[j])+p[j+1]*p[j+1])+p[j+2]*p[j+2]);\n"
    "  for(uint k=j;k<j+3;++k) {\n"
    "    float v=x[k]+(p[k]*g)*0.375f;\n"
    "    y[k]=v; shift[k]=(v>=0.5f)-(v< -0.5f);\n"
    "  }\n"
    "}\n";

static float sample(uint32_t *state) {
    *state = *state * 1664525u + 1013904223u;
    return (float)(*state >> 8) * 0x1p-24f - 0.5f;
}

int main(void) {
    @autoreleasepool {
        id<MTLDevice> device = MTLCreateSystemDefaultDevice();
        MTLCompileOptions *options = [MTLCompileOptions new];
        if (@available(macOS 15, *)) {
            options.mathMode = MTLMathModeSafe;
        } else {
            fprintf(stderr, "This test requires macOS 15 or later.\n");
            return 2;
        }
        NSError *error = nil;
        id<MTLLibrary> lib = [device newLibraryWithSource:source options:options error:&error];
        id<MTLFunction> fn = [lib newFunctionWithName:@"move3d"];
        id<MTLComputePipelineState> pipeline =
            fn ? [device newComputePipelineStateWithFunction:fn error:&error] : nil;
        id<MTLCommandQueue> queue = [device newCommandQueue];
        if (!pipeline || !queue) {
            NSLog(@"Metal unavailable or compilation failed. %@", error);
            return 2;
        }

        const unsigned count = 524288;
        const size_t bytes = count * 3 * sizeof(float);
        id<MTLBuffer> arrays[4];
        for (unsigned i=0; i<4; ++i) {
            arrays[i] = [device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
            if (!arrays[i]) return 2;
        }
        float *x = arrays[0].contents, *p = arrays[1].contents;
        uint32_t state = 42;
        for (unsigned i=0; i<3*count; ++i) {
            x[i] = sample(&state);
            p[i] = sample(&state) * 16.0f;
        }
        // Exact half-cell cases with zero momentum.
        x[0] = -0.5f; x[1] = 0.5f; x[2] = 0.0f;
        p[0] = p[1] = p[2] = 0.0f;
        const float *gpu = arrays[2].contents;
        const int32_t *shift = arrays[3].contents;
        unsigned different = 0, cells = 0;
        float peak = 0;
        float *reference = malloc(bytes);
        int32_t *expected = malloc(bytes);
        if (!reference || !expected) return 2;
        // Use shared inputs and outputs. Include submission and completion.
        double elapsed[2] = {0, 0};
        const int runs = 20;
        for (int pair = 0; pair <= runs; ++pair) {
            for (int side = 0; side < 2; ++side) {
                int metal = (pair + side) % 2;
                uint64_t start = clock_gettime_nsec_np(CLOCK_MONOTONIC);
                if (metal) {
                    id<MTLCommandBuffer> commands = [queue commandBuffer];
                    id<MTLComputeCommandEncoder> pass = [commands computeCommandEncoder];
                    if (!pass) return 2;
                    [pass setComputePipelineState:pipeline];
                    for (unsigned i=0; i<4; ++i) [pass setBuffer:arrays[i] offset:0 atIndex:i];
                    [pass dispatchThreads:MTLSizeMake(count,1,1)
                     threadsPerThreadgroup:MTLSizeMake(pipeline.threadExecutionWidth,1,1)];
                    [pass endEncoding];
                    [commands commit];
                    [commands waitUntilCompleted];
                    if (commands.status != MTLCommandBufferStatusCompleted) return 2;

                } else {
                    position_reference(count, x, p, reference, expected);
                }
                if (pair) elapsed[metal] += clock_gettime_nsec_np(CLOCK_MONOTONIC) - start;
            }
        }
        for (unsigned k=0; k<3*count; ++k) {
            if (!isfinite(gpu[k]) || !isfinite(reference[k])) return 1;
            different += memcmp(reference+k, gpu+k, sizeof(float)) != 0;
            cells += shift[k] != expected[k];
            peak = fmaxf(peak, fabsf(reference[k]-gpu[k]));
        }
        free(reference);
        free(expected);
        printf("%u particles, %u coordinate differences, %u cell differences, max %.9g\n",
               count, different, cells, peak);
        if (different || cells) return 1;
        printf("Mean time for %d runs: CPU %.3f ms, Metal %.3f ms\n",
               runs, elapsed[0]/runs/1e6, elapsed[1]/runs/1e6);
        return 0;
    }
}
