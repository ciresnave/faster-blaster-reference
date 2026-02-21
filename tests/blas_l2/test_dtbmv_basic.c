
/* Auto-generated test for dtbmv */
#include "../test_common.h"
#include <stdio.h>

extern void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda, double *x, int *incx, double *beta, double *y, int *incy);

static void test_dtbmv_basic(void) {
    TEST_SUITE("dtbmv basic");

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
        ASSERT_TRUE(compare_double_array(y, expected, m, (double)1e-6), "dtbmv result");
    }
}

int main(void) {
    srand(42);
    test_dtbmv_basic();
    print_test_summary("dtbmv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

