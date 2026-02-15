
/* Auto-generated test for dger (GER rank-1 update) */
#include "../test_common.h"
#include <stdio.h>

extern void dger_(int *m, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda);

static void test_dger_basic(void) {
    TEST_SUITE("dger basic");

    TEST_CASE("rank-1 update small");
    {
        int m = 2, n = 2, lda = 2, incx = 1, incy = 1;
        double alpha = (double)1.0;
        double a[] = {double(1), double(3), double(2), double(4)}; /* 2x2 col-major */
        double x[] = {double(1), double(2)};
        double y[] = {double(3), double(4)};
        double expected[4];

        /* compute expected: A + alpha * x * y^T */
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < m; ++row) {
                expected[row + col*lda] = a[row + col*lda] + alpha * x[row*incx] * y[col*incy];
            }
        }

        dger_(&m, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_TRUE(compare_double_array(a, expected, 4, (double)1e-6), "dger GER update");
    }
}

int main(void) {
    srand(42);
    test_dger_basic();
    print_test_summary("dger");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
