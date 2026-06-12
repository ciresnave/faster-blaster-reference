#include "../test_common.h"

extern void cblas_ddgmm_batch_strided(char side, int m, int n, const double *a,
                                      int lda, long long stride_a,
                                      const double *x, int incx,
                                      long long stride_x, double *b, int ldb,
                                      long long stride_b, int batch_count);

static void test_cblas_ddgmm_batch_strided_basic(void) {
    TEST_SUITE("cblas_ddgmm_batch_strided basic");

    TEST_CASE("left strided offset windows with incx = -1 preserve guards");
    {
        const double a_buf[] = {
            111.0,
            1.0, 2.0, 99.0, 3.0, 4.0, 98.0, 97.0,
            10.0, 20.0, 88.0, 30.0, 40.0, 87.0, 222.0
        };
        const double x_buf[] = {777.0, 3.0, 2.0, 666.0, 5.0, 4.0, 555.0};
        double b_buf[] = {
            -1.0,
            -10.0, -20.0, -30.0, -40.0, -50.0, -60.0, -70.0,
            -80.0, -90.0, -100.0, -110.0, -120.0, -130.0, -2.0
        };
        const double expected_a[] = {
            111.0,
            1.0, 2.0, 99.0, 3.0, 4.0, 98.0, 97.0,
            10.0, 20.0, 88.0, 30.0, 40.0, 87.0, 222.0
        };
        const double expected_x[] = {777.0, 3.0, 2.0, 666.0, 5.0, 4.0, 555.0};
        const double expected_b[] = {
            -1.0,
            2.0, 6.0, -30.0, 6.0, 12.0, -60.0, -70.0,
            40.0, 100.0, -100.0, 120.0, 200.0, -130.0, -2.0
        };

        cblas_ddgmm_batch_strided('L', 2, 2, a_buf + 1, 3, 7, x_buf + 1, -1, 3,
                                  b_buf + 1, 3, 7, 2);
        ASSERT_TRUE(compare_double_array(a_buf, expected_a, 15, 0.0),
                    "cblas_ddgmm_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_double_array(x_buf, expected_x, 7, 0.0),
                    "cblas_ddgmm_batch_strided offset X unchanged");
        ASSERT_TRUE(compare_double_array(b_buf, expected_b, 15, 1.0E-12),
                    "cblas_ddgmm_batch_strided offset output");
    }

    TEST_CASE("right strided batches update every matrix");
    {
        const double a_buf[] = {
            1.0, 2.0, 99.0, 3.0, 4.0, 98.0, 97.0,
            10.0, 20.0, 88.0, 30.0, 40.0, 87.0, 86.0
        };
        const double x_buf[] = {5.0, 7.0, 777.0, 2.0, 3.0, 666.0};
        double b_buf[14] = {0.0};
        const double expected_b[] = {
            5.0, 10.0, 0.0, 21.0, 28.0, 0.0, 0.0,
            20.0, 40.0, 0.0, 90.0, 120.0, 0.0, 0.0
        };

        cblas_ddgmm_batch_strided('R', 2, 2, a_buf, 3, 7, x_buf, 1, 3,
                                  b_buf, 3, 7, 2);
        ASSERT_TRUE(compare_double_array(b_buf, expected_b, 14, 1.0E-12),
                    "cblas_ddgmm_batch_strided right batches");
    }

    TEST_CASE("special IEEE values propagate through strided outputs");
    {
        const double a_buf[] = {1.0, 123.0, 2.0, 456.0};
        const double x_buf[] = {NAN, 789.0, INFINITY, 654.0};
        double b_buf[] = {-1.0, -2.0, -3.0, -4.0};
        const double expected_b[] = {NAN, -2.0, INFINITY, -4.0};

        cblas_ddgmm_batch_strided('R', 1, 1, a_buf, 1, 2, x_buf, 1, 2, b_buf, 1, 2, 2);
        ASSERT_TRUE(compare_double_array_ieee(b_buf, expected_b, 4, 0.0),
                    "cblas_ddgmm_batch_strided IEEE outputs");
    }

    TEST_CASE("invalid side quick return leaves output unchanged");
    {
        const double a_buf[] = {1.0, 2.0, 3.0, 4.0};
        const double x_buf[] = {1.0, 2.0, 3.0, 4.0};
        double b_buf[] = {NAN, -0.0, INFINITY, 3.0};
        const double expected_b[] = {NAN, -0.0, INFINITY, 3.0};

        cblas_ddgmm_batch_strided('Q', 1, 1, a_buf, 1, 2, x_buf, 1, 2, b_buf, 1, 2, 2);
        ASSERT_TRUE(compare_double_array_ieee(b_buf, expected_b, 4, 0.0),
                    "cblas_ddgmm_batch_strided invalid side");
    }

    TEST_CASE("batch_count zero quick return with NULL inputs leaves output unchanged");
    {
        double b_buf[] = {NAN, -0.0, INFINITY, 3.0};
        const double expected_b[] = {NAN, -0.0, INFINITY, 3.0};

        cblas_ddgmm_batch_strided('L', 2, 2, NULL, 2, 7, NULL, 1, 3, b_buf, 2, 7, 0);
        ASSERT_TRUE(compare_double_array_ieee(b_buf, expected_b, 4, 0.0),
                    "cblas_ddgmm_batch_strided zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_ddgmm_batch_strided_basic();
    print_test_summary("cblas_ddgmm_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}