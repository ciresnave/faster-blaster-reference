/* Test for ddgmm_ */
#include "../test_common.h"
#include <stdlib.h>

extern void ddgmm_(char *side, int *m, int *n, double *a, int *lda, double *x, int *incx, double *b, int *ldb,
                   int *info);

static void test_ddgmm_basic(void) {
    TEST_SUITE("ddgmm_ basic");

    TEST_CASE("left offset window with incx = -1 preserves guards");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldb = 3;
        double a_buf[] = {111.0, 1.0, 2.0, 99.0, 3.0, 4.0, 222.0};
        double x_buf[] = {777.0, 3.0, 2.0, 666.0};
        double b_buf[] = {-1.0, -10.0, -20.0, -30.0, -40.0, -50.0, -2.0};
        const double expected_a[] = {111.0, 1.0, 2.0, 99.0, 3.0, 4.0, 222.0};
        const double expected_x[] = {777.0, 3.0, 2.0, 666.0};
        const double expected_b[] = {-1.0, 2.0, 6.0, -30.0, 6.0, 12.0, -2.0};
        int info = -1;

        ddgmm_(&side, &m, &n, a_buf + 1, &lda, x_buf + 1, &incx, b_buf + 1, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "left negative incx info");
        ASSERT_TRUE(compare_double_array(a_buf, expected_a, 7, 0.0), "left input A unchanged");
        ASSERT_TRUE(compare_double_array(x_buf, expected_x, 4, 0.0), "left input X unchanged");
        ASSERT_TRUE(compare_double_array(b_buf, expected_b, 7, 1.0E-12), "left offset output");
    }

    TEST_CASE("right negative stride scales columns and preserves guards");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldb = 3;
        double a_buf[] = {111.0, 1.0, 2.0, 99.0, 3.0, 4.0, 222.0};
        double x_buf[] = {888.0, 7.0, 5.0, 777.0};
        double b_buf[] = {-1.0, -10.0, -20.0, -30.0, -40.0, -50.0, -2.0};
        const double expected_b[] = {-1.0, 5.0, 10.0, -30.0, 21.0, 28.0, -2.0};
        int info = -1;

        ddgmm_(&side, &m, &n, a_buf + 1, &lda, x_buf + 1, &incx, b_buf + 1, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "right negative incx info");
        ASSERT_TRUE(compare_double_array(b_buf, expected_b, 7, 1.0E-12), "right negative incx output");
    }

    TEST_CASE("reports invalid parameters without touching output");
    {
        char side = 'Q';
        int m = 2;
        int n = 2;
        int lda = 2;
        int incx = 1;
        int ldb = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double x[2] = {5.0, 6.0};
        double b[] = {NAN, -0.0, INFINITY, 3.0};
        const double expected_b[] = {NAN, -0.0, INFINITY, 3.0};
        int info = 0;

        ddgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "invalid side info");
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 4, 0.0), "invalid side preserves output");

        side = 'L';
        incx = 0;
        info = 0;
        ddgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -7, "zero incx info");
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 4, 0.0), "zero incx preserves output");

        m = -1;
        incx = 1;
        info = 0;
        ddgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -2, "negative m info");

        m = 2;
        n = -1;
        info = 0;
        ddgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -3, "negative n info");

        n = 2;
        lda = 1;
        info = 0;
        ddgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -5, "short lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        ddgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -9, "short ldb info");
    }

    TEST_CASE("zero dimensions quick return with NULL inputs leaves output unchanged");
    {
        char side = 'L';
        int m = 0;
        int n = 2;
        int lda = 1;
        int incx = 1;
        int ldb = 1;
        double b[] = {NAN, -0.0};
        const double expected_b[] = {NAN, -0.0};
        int info = -1;

        ddgmm_(&side, &m, &n, NULL, &lda, NULL, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zero-dimension info");
        ASSERT_TRUE(compare_double_array_ieee(b, expected_b, 2, 0.0), "zero-dimension preserves output");
    }
}

int main(void) {
    srand(42);
    test_ddgmm_basic();
    print_test_summary("ddgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
