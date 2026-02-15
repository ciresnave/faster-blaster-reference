
/* Auto-generated test for stpmv */
#include "../test_common.h"
#include <stdio.h>

extern void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda, float *x, int *incx, float *beta, float *y, int *incy);

static void test_stpmv_basic(void) {
    TEST_SUITE("stpmv basic");

    TEST_CASE("no-transpose small matrix");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        float alpha = (float)1.0, beta = (float)0.0;

        float a[] = {float(1), float(4), float(2), float(5), float(3), float(6)}; /* col-major 2x3 */
        float x[] = {float(1), float(1), float(1)};
        float y[2] = {float(0), float(0)};
        float expected[] = {float(6), float(15)};

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, m, (float)1e-6), "stpmv result");
    }
}

int main(void) {
    srand(42);
    test_stpmv_basic();
    print_test_summary("stpmv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
