
/* Auto-generated test for dsymv */
#include "../test_common.h"
#include <stdio.h>

extern void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda, double *x, int *incx, double *beta, double *y, int *incy);

static void test_dsymv_basic(void) {
    TEST_SUITE("dsymv basic");

    TEST_CASE("no-transpose small matrix");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        double alpha = (double)1.0, beta = (double)0.0;

        double a[] = {double(1), double(4), double(2), double(5), double(3), double(6)}; /* col-major 2x3 */
        double x[] = {double(1), double(1), double(1)};
        double y[2] = {double(0), double(0)};
        double expected[] = {double(6), double(15)};

        dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, m, (double)1e-6), "dsymv result");
    }
}

int main(void) {
    srand(42);
    test_dsymv_basic();
    print_test_summary("dsymv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
