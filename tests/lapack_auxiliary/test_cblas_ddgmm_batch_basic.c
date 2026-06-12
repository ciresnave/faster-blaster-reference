#include "../test_common.h"

extern void cblas_ddgmm_batch(char side, int m, int n, const double *a, int lda, const double *x, int incx,
                              double *b, int ldb, int batch_count);

static void test_cblas_ddgmm_batch_basic(void) {
    TEST_SUITE("cblas_ddgmm_batch basic");

    TEST_CASE("left batch offset with incx = -1 preserves guards");
    {
        const double a_buf[] = {111.0, 1.0, 2.0, 99.0, 3.0, 4.0, 98.0,
                                10.0, 20.0, 97.0, 30.0, 40.0, 96.0, 222.0};
        const double x_buf[] = {777.0, 3.0, 2.0, 5.0, 4.0, 666.0};
        double b_buf[] = {-1.0, -10.0, -20.0, -30.0, -40.0, -50.0, -60.0,
                          -70.0, -80.0, -90.0, -100.0, -110.0, -120.0, -2.0};
        const double expected_a[] = {111.0, 1.0, 2.0, 99.0, 3.0, 4.0, 98.0,
                                     10.0, 20.0, 97.0, 30.0, 40.0, 96.0, 222.0};
        const double expected_x[] = {777.0, 3.0, 2.0, 5.0, 4.0, 666.0};
        const double expected_b[] = {-1.0, 2.0, 6.0, -30.0, 6.0, 12.0, -60.0,
                                     40.0, 100.0, -90.0, 120.0, 200.0, -120.0, -2.0};

        cblas_ddgmm_batch('L', 2, 2, a_buf + 1, 3, x_buf + 1, -1, b_buf + 1, 3, 2);
        ASSERT_TRUE(compare_double_array(a_buf, expected_a, 14, 0.0), "cblas_ddgmm_batch subset A unchanged");
        ASSERT_TRUE(compare_double_array(x_buf, expected_x, 6, 0.0), "cblas_ddgmm_batch offset X unchanged");
        ASSERT_TRUE(compare_double_array(b_buf, expected_b, 14, 1.0E-12), "cblas_ddgmm_batch offset output");
    }

    TEST_CASE("right batch updates every matrix");
    {
        const double a[] = {1.0, 2.0, 3.0, 4.0, 10.0, 20.0, 30.0, 40.0};
        const double x[] = {5.0, 7.0, 2.0, 3.0};
        double b[8] = {0.0};
        const double expected[] = {5.0, 10.0, 21.0, 28.0, 20.0, 40.0, 90.0, 120.0};

        cblas_ddgmm_batch('R', 2, 2, a, 2, x, 1, b, 2, 2);
        ASSERT_TRUE(compare_double_array(b, expected, 8, 1.0E-12), "cblas_ddgmm_batch right batches");
    }

    TEST_CASE("special IEEE values propagate through outputs");
    {
        const double a[] = {1.0, 2.0};
        const double x[] = {NAN, INFINITY};
        double b[] = {0.0, 0.0};
        const double expected[] = {NAN, INFINITY};

        cblas_ddgmm_batch('R', 1, 1, a, 1, x, 1, b, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(b, expected, 2, 0.0), "cblas_ddgmm_batch IEEE outputs");
    }

    TEST_CASE("invalid side quick return leaves output unchanged");
    {
        const double a[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        const double x[] = {1.0, 2.0, 3.0, 4.0};
        double b[] = {NAN, -0.0, 1.0, -1.0, INFINITY, -INFINITY, 5.0, 6.0};
        const double expected[] = {NAN, -0.0, 1.0, -1.0, INFINITY, -INFINITY, 5.0, 6.0};

        cblas_ddgmm_batch('Q', 2, 2, a, 2, x, 1, b, 2, 2);
        ASSERT_TRUE(compare_double_array_ieee(b, expected, 8, 0.0), "cblas_ddgmm_batch invalid side");
    }

    TEST_CASE("batch_count zero quick return with NULL inputs leaves output unchanged");
    {
        double b[] = {NAN, -0.0, INFINITY, 3.0};
        const double expected[] = {NAN, -0.0, INFINITY, 3.0};

        cblas_ddgmm_batch('L', 2, 2, NULL, 2, NULL, 1, b, 2, 0);
        ASSERT_TRUE(compare_double_array_ieee(b, expected, 4, 0.0), "cblas_ddgmm_batch zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_ddgmm_batch_basic();
    print_test_summary("cblas_ddgmm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}