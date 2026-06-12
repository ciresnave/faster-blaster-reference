#include "../test_common.h"

extern void cblas_sdgmm_batch_strided(char side, int m, int n, const float *a,
                                      int lda, long long stride_a,
                                      const float *x, int incx,
                                      long long stride_x, float *b, int ldb,
                                      long long stride_b, int batch_count);

static void test_cblas_sdgmm_batch_strided_basic(void) {
    TEST_SUITE("cblas_sdgmm_batch_strided basic");

    TEST_CASE("left strided offset windows with incx = -1 preserve guards");
    {
        const float a_buf[] = {
            111.0F,
            1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 98.0F, 97.0F,
            10.0F, 20.0F, 88.0F, 30.0F, 40.0F, 87.0F, 222.0F
        };
        const float x_buf[] = {777.0F, 3.0F, 2.0F, 666.0F, 5.0F, 4.0F, 555.0F};
        float b_buf[] = {
            -1.0F,
            -10.0F, -20.0F, -30.0F, -40.0F, -50.0F, -60.0F, -70.0F,
            -80.0F, -90.0F, -100.0F, -110.0F, -120.0F, -130.0F, -2.0F
        };
        const float expected_a[] = {
            111.0F,
            1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 98.0F, 97.0F,
            10.0F, 20.0F, 88.0F, 30.0F, 40.0F, 87.0F, 222.0F
        };
        const float expected_x[] = {777.0F, 3.0F, 2.0F, 666.0F, 5.0F, 4.0F, 555.0F};
        const float expected_b[] = {
            -1.0F,
            2.0F, 6.0F, -30.0F, 6.0F, 12.0F, -60.0F, -70.0F,
            40.0F, 100.0F, -100.0F, 120.0F, 200.0F, -130.0F, -2.0F
        };

        cblas_sdgmm_batch_strided('L', 2, 2, a_buf + 1, 3, 7, x_buf + 1, -1, 3,
                                  b_buf + 1, 3, 7, 2);
        ASSERT_TRUE(compare_float_array(a_buf, expected_a, 15, 0.0F),
                    "cblas_sdgmm_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_float_array(x_buf, expected_x, 7, 0.0F),
                    "cblas_sdgmm_batch_strided offset X unchanged");
        ASSERT_TRUE(compare_float_array(b_buf, expected_b, 15, 1.0E-6F),
                    "cblas_sdgmm_batch_strided offset output");
    }

    TEST_CASE("right strided batches update every matrix");
    {
        const float a_buf[] = {
            1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 98.0F, 97.0F,
            10.0F, 20.0F, 88.0F, 30.0F, 40.0F, 87.0F, 86.0F
        };
        const float x_buf[] = {5.0F, 7.0F, 777.0F, 2.0F, 3.0F, 666.0F};
        float b_buf[14] = {0.0F};
        const float expected_b[] = {
            5.0F, 10.0F, 0.0F, 21.0F, 28.0F, 0.0F, 0.0F,
            20.0F, 40.0F, 0.0F, 90.0F, 120.0F, 0.0F, 0.0F
        };

        cblas_sdgmm_batch_strided('R', 2, 2, a_buf, 3, 7, x_buf, 1, 3,
                                  b_buf, 3, 7, 2);
        ASSERT_TRUE(compare_float_array(b_buf, expected_b, 14, 1.0E-6F),
                    "cblas_sdgmm_batch_strided right batches");
    }

    TEST_CASE("special IEEE values propagate through strided outputs");
    {
        const float a_buf[] = {1.0F, 123.0F, 2.0F, 456.0F};
        const float x_buf[] = {(float)NAN, 789.0F, (float)INFINITY, 654.0F};
        float b_buf[] = {-1.0F, -2.0F, -3.0F, -4.0F};
        const float expected_b[] = {(float)NAN, -2.0F, (float)INFINITY, -4.0F};

        cblas_sdgmm_batch_strided('R', 1, 1, a_buf, 1, 2, x_buf, 1, 2, b_buf, 1, 2, 2);
        ASSERT_TRUE(compare_float_array_ieee(b_buf, expected_b, 4, 0.0F),
                    "cblas_sdgmm_batch_strided IEEE outputs");
    }

    TEST_CASE("invalid side quick return leaves output unchanged");
    {
        const float a_buf[] = {1.0F, 2.0F, 3.0F, 4.0F};
        const float x_buf[] = {1.0F, 2.0F, 3.0F, 4.0F};
        float b_buf[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};
        const float expected_b[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};

        cblas_sdgmm_batch_strided('Q', 1, 1, a_buf, 1, 2, x_buf, 1, 2, b_buf, 1, 2, 2);
        ASSERT_TRUE(compare_float_array_ieee(b_buf, expected_b, 4, 0.0F),
                    "cblas_sdgmm_batch_strided invalid side");
    }

    TEST_CASE("batch_count zero quick return with NULL inputs leaves output unchanged");
    {
        float b_buf[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};
        const float expected_b[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};

        cblas_sdgmm_batch_strided('L', 2, 2, NULL, 2, 7, NULL, 1, 3, b_buf, 2, 7, 0);
        ASSERT_TRUE(compare_float_array_ieee(b_buf, expected_b, 4, 0.0F),
                    "cblas_sdgmm_batch_strided zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_sdgmm_batch_strided_basic();
    print_test_summary("cblas_sdgmm_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}