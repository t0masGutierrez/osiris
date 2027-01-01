// Optional single precision implementation of filter_3d in os-vdf-smooth.f90.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

// The array order in Fortran is (component, x, y, z). Each pass updates the
// full extent of the other two axes. Keep the outer cells on this axis intact.
static NSString *const source =
    @"#include <metal_stdlib>\n"
    "using namespace metal;\n"
    "kernel void smooth3d(device const float *src [[buffer(0)]],\n"
    "                     device float *dst [[buffer(1)]],\n"
    "                     constant uint *params [[buffer(2)]],\n"
    "                     constant float *weights [[buffer(3)]],\n"
    "                     uint i [[thread_position_in_grid]]) {\n"
    "    uint stride = params[0], size = params[1], r = params[2];\n"
    "    uint pos = (i / stride) % size;\n"
    "    if (pos < r || pos >= size - r) { dst[i] = src[i]; return; }\n"
    "    uint first = i - r * stride;\n"
    "    float sum = src[first] * weights[0];\n"
    "    for (uint k = 1; k <= 2 * r; ++k)\n"
    "        sum += src[first + k * stride] * weights[k];\n"
    "    dst[i] = sum;\n"
    "}\n";

static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> pipeline;

static void prepare(void) {
    id<MTLDevice> device = MTLCreateSystemDefaultDevice();
    MTLCompileOptions *options = [MTLCompileOptions new];
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 150000
    if (@available(macOS 15, *)) {
        options.mathMode = MTLMathModeSafe;
    } else
#endif
    {
        // Older systems have only this switch for accurate floating point.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
        options.fastMathEnabled = NO;
#pragma clang diagnostic pop
    }
    NSError *error = nil;
    id<MTLLibrary> lib = [device newLibraryWithSource:source options:options error:&error];
    id<MTLFunction> fn = [lib newFunctionWithName:@"smooth3d"];
    if (fn) pipeline = [device newComputePipelineStateWithFunction:fn error:&error];
    if (pipeline) queue = [device newCommandQueue];
    if (!queue) {
        fprintf(stderr, "Metal 3D smoothing unavailable. Using CPU. %s\n",
                error ? error.localizedDescription.UTF8String : "Check the Metal device.");
    }
}

static int fallback(const char *reason) {
    fprintf(stderr, "Metal 3D smoothing failed. Using CPU. %s\n", reason);
    return 0;
}

// Return 1 only when the complete result has replaced the Fortran array.
// No partial update can reach the CPU fallback, even on a GPU command error.
int metal_filter_3d(float *values, const int dims[4], const int widths[3],
                    int radius, const float *weights) {
    const char *enabled = getenv("OSIRIS_METAL");
    if (!enabled || strcmp(enabled, "1") != 0) return 0;

    @autoreleasepool {
        static dispatch_once_t init;
        dispatch_once(&init, ^{ prepare(); });
        if (!queue) return 0;

        // Metal setBytes accepts at most 4096 bytes per argument.
        if (radius < 1 || radius > 511) return fallback("Unsupported filter width.");
        size_t count = 1;
        for (int d = 0; d < 4; ++d) {
            if (dims[d] < 1 || count > UINT32_MAX / dims[d])
                return fallback("Grid exceeds the 32-bit index range.");
            count *= dims[d];
        }
        size_t bytes = count * sizeof(float);
        if (bytes > queue.device.maxBufferLength) return fallback("Grid exceeds buffer limit.");

        // Keep at most one idle pair. Concurrent callers need exclusive
        // buffers until the GPU has finished and the result has been copied.
        static id<MTLBuffer> cachedInput, cachedOutput;
        id<MTLBuffer> src = nil, dst = nil;
        @synchronized (queue) {
            if (cachedInput.length >= bytes) {
                src = cachedInput;
                dst = cachedOutput;
            }
            cachedInput = nil;
            cachedOutput = nil;
        }
        if (!src) {
            src = [queue.device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
            dst = [queue.device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        }
        id<MTLCommandBuffer> commands = [queue commandBuffer];
        if (!src || !dst || !commands) return fallback("Could not allocate Metal buffers.");

        memcpy(src.contents, values, bytes);
        uint32_t stride = dims[0];
        for (int axis = 0; axis < 3; ++axis) {
            int r = widths[axis];
            if (r < 0 || r > radius || 2 * r >= dims[axis+1])
                return fallback("Invalid filter width.");
            if (r > 0) {
                // Separate encoders preserve the x, y, z dependencies.
                id<MTLComputeCommandEncoder> pass = [commands computeCommandEncoder];
                if (!pass) return fallback("Could not encode the filter.");
                uint32_t params[] = {stride, dims[axis+1], r};
                const float *coeff = weights + axis * (2 * radius + 1) + radius - r;
                [pass setComputePipelineState:pipeline];
                [pass setBuffer:src offset:0 atIndex:0];
                [pass setBuffer:dst offset:0 atIndex:1];
                [pass setBytes:params length:sizeof(params) atIndex:2];
                [pass setBytes:coeff length:(2 * r + 1) * sizeof(float) atIndex:3];
                [pass dispatchThreads:MTLSizeMake(count, 1, 1)
                 threadsPerThreadgroup:MTLSizeMake(pipeline.threadExecutionWidth, 1, 1)];
                [pass endEncoding];
                id<MTLBuffer> tmp = src;
                src = dst;
                dst = tmp;
            }
            stride *= dims[axis+1];
        }
        [commands commit];
        [commands waitUntilCompleted];
        if (commands.status != MTLCommandBufferStatusCompleted)
            return fallback(commands.error.localizedDescription.UTF8String ?: "GPU command failed.");

        memcpy(values, src.contents, bytes);
        @synchronized (queue) {
            cachedInput = src;
            cachedOutput = dst;
        }
        static dispatch_once_t report;
        dispatch_once(&report, ^{
            fprintf(stderr, "Metal 3D smoothing completed on %s\n", queue.device.name.UTF8String);
        });
        return 1;
    }
}
