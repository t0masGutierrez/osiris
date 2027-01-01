// Run several grid sizes in one process to check buffer reuse and growth.
#include <stdio.h>
#include <stdlib.h>

int metal_filter_3d(float *, const int *, const int *, int, const float *);

static int check(int n, int seed) {
    const int dims[] = {1, n, 4, 4}, widths[] = {1, 0, 0};
    const float weights[9] = {0.25f, 0.5f, 0.25f};
    float values[16 * n];
    for (int i = 0; i < 16 * n; ++i)
        values[i] = seed + (i % n) * (i % n);
    if (!metal_filter_3d(values, dims, widths, 1, weights)) return 1;
    for (int i = 0; i < 16 * n; ++i) {
        int x = i % n;
        float expected = seed + x * x + (x > 0 && x < n - 1 ? 0.5f : 0);
        if (values[i] != expected) {
            fprintf(stderr, "grid %d index %d expected %g got %g\n", n, i, expected, values[i]);
            return 1;
        }
    }
    return 0;
}

int main(void) {
    return check(8, 1) || check(8, 12) || check(128, 35) || check(5, 7);
}
