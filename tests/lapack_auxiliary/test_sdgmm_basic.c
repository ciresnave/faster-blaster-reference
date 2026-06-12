/* Test for sdgmm_ */
#include "../test_common.h"
#include <stdlib.h>

extern void sdgmm_(char *side, int *m, int *n, float *a, int *lda, float *x, int *incx, float *b, int *ldb, int *info);

static void test_sdgmm_basic(void) {
    TEST_SUITE("sdgmm_ basic");

    TEST_CASE("left offset window with incx = -1 preserves guards");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldb = 3;
        float a_buf[] = {111.0F, 1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 222.0F};
        float x_buf[] = {777.0F, 3.0F, 2.0F, 666.0F};
        float b_buf[] = {-1.0F, -10.0F, -20.0F, -30.0F, -40.0F, -50.0F, -2.0F};
        const float expected_a[] = {111.0F, 1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 222.0F};
        const float expected_x[] = {777.0F, 3.0F, 2.0F, 666.0F};
        const float expected_b[] = {-1.0F, 2.0F, 6.0F, -30.0F, 6.0F, 12.0F, -2.0F};
        int info = -1;

        sdgmm_(&side, &m, &n, a_buf + 1, &lda, x_buf + 1, &incx, b_buf + 1, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "left negative incx info");
        ASSERT_TRUE(compare_float_array(a_buf, expected_a, 7, 0.0F), "left input A unchanged");
        ASSERT_TRUE(compare_float_array(x_buf, expected_x, 4, 0.0F), "left input X unchanged");
        ASSERT_TRUE(compare_float_array(b_buf, expected_b, 7, 1.0E-6F), "left offset output");
    }

    TEST_CASE("right negative stride scales columns and preserves guards");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldb = 3;
        float a_buf[] = {111.0F, 1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 222.0F};
        float x_buf[] = {888.0F, 7.0F, 5.0F, 777.0F};
        float b_buf[] = {-1.0F, -10.0F, -20.0F, -30.0F, -40.0F, -50.0F, -2.0F};
        const float expected_b[] = {-1.0F, 5.0F, 10.0F, -30.0F, 21.0F, 28.0F, -2.0F};
        int info = -1;

        sdgmm_(&side, &m, &n, a_buf + 1, &lda, x_buf + 1, &incx, b_buf + 1, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "right negative incx info");
        ASSERT_TRUE(compare_float_array(b_buf, expected_b, 7, 1.0E-6F), "right negative incx output");
    }

    TEST_CASE("reports invalid parameters without touching output");
    {
        char side = 'Q';
        int m = 2;
        int n = 2;
        int lda = 2;
        int incx = 1;
        int ldb = 2;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float x[2] = {5.0F, 6.0F};
        float b[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};
        const float expected_b[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};
        int info = 0;

        sdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "invalid side info");
        ASSERT_TRUE(compare_float_array_ieee(b, expected_b, 4, 0.0F), "invalid side preserves output");

        side = 'L';
        incx = 0;
        info = 0;
        sdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -7, "zero incx info");
        ASSERT_TRUE(compare_float_array_ieee(b, expected_b, 4, 0.0F), "zero incx preserves output");

        m = -1;
        incx = 1;
        info = 0;
        sdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -2, "negative m info");

        m = 2;
        n = -1;
        info = 0;
        sdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -3, "negative n info");

        n = 2;
        lda = 1;
        info = 0;
        sdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, -5, "short lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        sdgmm_(&side, &m, &n, a, &lda, x, &incx, b, &ldb, &info);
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
        float b[] = {(float)NAN, -0.0F};
        const float expected_b[] = {(float)NAN, -0.0F};
        int info = -1;

        sdgmm_(&side, &m, &n, NULL, &lda, NULL, &incx, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zero-dimension info");
        ASSERT_TRUE(compare_float_array_ieee(b, expected_b, 2, 0.0F), "zero-dimension preserves output");
    }
}

int main(void) {
    srand(42);
    test_sdgmm_basic();
    print_test_summary("sdgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
