
/* Auto-generated test for sger (GER rank-1 update) */
#include "../test_common.h"
#include <stdio.h>

extern void sger_(int *m, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda);

static void test_sger_basic(void) {
    TEST_SUITE("sger basic");

    TEST_CASE("rank-1 update small");
    {
        int m = 2, n = 2, lda = 2, incx = 1, incy = 1;
        float alpha = 1.0f;
        float a[] = {1.0f, 3.0f, 2.0f, 4.0f}; /* 2x2 col-major */
        float x[] = {1.0f, 2.0f};
        float y[] = {3.0f, 4.0f};
        float expected[4];

        /* compute expected: A + alpha * x * y^T */
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < m; ++row) {
                expected[row + col * lda] = a[row + col * lda] + alpha * x[row * incx] * y[col * incy];
            }
        }

        sger_(&m, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_TRUE(compare_float_array(a, expected, 4, 1e-6f), "sger GER update");
    }

    TEST_CASE("rank-1 update with strides");
    {
        int m = 2, n = 2, lda = 2;
        /* use non-unit strides: incx = 2, incy = 2 */
        int incx = 2, incy = 2;
        float alpha = 1.0f;
        /* a will be reset for this case */
        float a[] = {1.0f, 3.0f, 2.0f, 4.0f};
        /* x and y use spacing between elements */
        float x[] = {1.0f, 0.0f, 2.0f}; /* x[0]=1, x[2]=2 */
        float y[] = {3.0f, 0.0f, 4.0f}; /* y[0]=3, y[2]=4 */
        float expected[4];

        /* compute expected using strides */
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < m; ++row) {
                expected[row + col * lda] = a[row + col * lda] + alpha * x[row * incx] * y[col * incy];
            }
        }

        sger_(&m, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_TRUE(compare_float_array(a, expected, 4, 1e-6f), "sger GER update with strides");
    }
}

int main(void) {
    srand(42);
    test_sger_basic();
    print_test_summary("sger");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

