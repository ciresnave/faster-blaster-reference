/* Test for zdgmm_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zdgmm_(char *side, int *m, int *n, double *a, int *lda, double *x, int *incx, double *b, int *ldb);

static void test_zdgmm_basic(void) {
    TEST_SUITE("zdgmm_ basic");

    TEST_CASE("left offset window with incx = -1 preserves guards");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldb = 3;
        double a_buf[] = {11.0, 1.0, 1.0, 1.0, 2.0, -1.0, 9.0, 0.0, 3.0, 2.0, 4.0, 0.0, 22.0, -1.0};
        double x_buf[] = {77.0, 0.0, 3.0, 0.0, 2.0, 0.0, 66.0, 0.0};
        double b_buf[] = {-1.0, 0.0, -10.0, 1.0, -20.0, 1.0, -30.0, 1.0, -40.0, 1.0, -50.0, 1.0, -2.0, 0.0};
        const double expected_b[] = {-1.0, 0.0, 2.0, 2.0, 6.0, -3.0, -30.0, 1.0, 6.0, 4.0, 12.0, 0.0, -2.0, 0.0};

        zdgmm_(&side, &m, &n, a_buf + 2, &lda, x_buf + 2, &incx, b_buf + 2, &ldb);
        ASSERT_TRUE(compare_double_array_ieee(b_buf, expected_b, 14, 1.0E-12), "left offset output");
    }

    TEST_CASE("right negative stride scales columns and preserves guards");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldb = 3;
        double a_buf[] = {11.0, 1.0, 1.0, 1.0, 2.0, -1.0, 9.0, 0.0, 3.0, 0.0, 4.0, 2.0, 22.0, -1.0};
        double x_buf[] = {88.0, 0.0, 0.0, 1.0, 2.0, 0.0, 77.0, 0.0};
        double b_buf[] = {-1.0, 0.0, -10.0, 1.0, -20.0, 1.0, -30.0, 1.0, -40.0, 1.0, -50.0, 1.0, -2.0, 0.0};
        const double expected_b[] = {-1.0, 0.0, 2.0, 2.0, 4.0, -2.0, -30.0, 1.0, 0.0, 3.0, -2.0, 4.0, -2.0, 0.0};

        zdgmm_(&side, &m, &n, a_buf + 2, &lda, x_buf + 2, &incx, b_buf + 2, &ldb);
        ASSERT_TRUE(compare_double_array_ieee(b_buf, expected_b, 14, 1.0E-12), "right negative incx output");
    }

    TEST_CASE("invalid side and zero incx preserve output");
    {
        char side = 'Q';
        int m = 2;
        int n = 2;
        int lda = 2;
        int incx = 1;
        int ldb = 2;
        double a[] = {1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0};
        double x[] = {5.0, 0.0, 6.0, 0.0};
        double b[] = {NAN, 1.0, -7.0, 0.0, INFINITY, -2.0, -8.0, 0.0};
        const double expected_b[] = {NAN, 1.0, -7.0, 0.0, INFINITY, -2.0, -8.0, 0.0};

        zdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb);
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 8, 0.0), "invalid side preserves output");

        side = 'L';
        incx = 0;
        zdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb);
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 8, 0.0), "zero incx preserves output");
    }

    TEST_CASE("non-positive dimensions with NULL inputs leave output unchanged");
    {
        char side = 'L';
        int m = 0;
        int n = 2;
        int lda = 1;
        int incx = 1;
        int ldb = 1;
        double b[] = {NAN, 1.0, -7.0, 0.0};
        const double expected_b[] = {NAN, 1.0, -7.0, 0.0};

        zdgmm_(&side, &m, &n, NULL, &lda, NULL, &incx, b, &ldb);
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 4, 0.0), "zero dimension preserves output");
    }
}

int main(void) {
    srand(42);
    test_zdgmm_basic();
    print_test_summary("zdgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
