
/* Auto-generated test for dsbmv */
#include "../test_common.h"
#include <stdio.h>

extern void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda, double *x, int *incx, double *beta, double *y, int *incy);

static void test_dsbmv_basic(void) {
    TEST_SUITE("dsbmv basic");

    TEST_CASE("no-transpose small matrix");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        double alpha = (double)1.0, beta = (double)0.0;

        double a[] = {1, 4, 2, 5, 3, 6}; /* col-major 2x3 */
        double x[] = {1, 1, 1};
        double y[2] = {0, 0};
        double expected[] = {6, 15};

        dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, m, (double)1e-6), "dsbmv result");
    }
}

int main(void) {
    srand(42);
    test_dsbmv_basic();
    print_test_summary("dsbmv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

