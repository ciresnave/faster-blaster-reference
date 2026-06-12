#include "../test_common.h"

extern void cblas_sdgmm_batch(char side, int m, int n, const float *a, int lda, const float *x, int incx, float *b,
                              int ldb, int batch_count);

static void test_cblas_sdgmm_batch_basic(void) {
    TEST_SUITE("cblas_sdgmm_batch basic");

    TEST_CASE("left batch offset with incx = -1 preserves guards");
    {
        const float a_buf[] = {111.0F, 1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 98.0F,
                               10.0F, 20.0F, 97.0F, 30.0F, 40.0F, 96.0F, 222.0F};
        const float x_buf[] = {777.0F, 3.0F, 2.0F, 5.0F, 4.0F, 666.0F};
        float b_buf[] = {-1.0F, -10.0F, -20.0F, -30.0F, -40.0F, -50.0F, -60.0F,
                         -70.0F, -80.0F, -90.0F, -100.0F, -110.0F, -120.0F, -2.0F};
        const float expected_a[] = {111.0F, 1.0F, 2.0F, 99.0F, 3.0F, 4.0F, 98.0F,
                                    10.0F, 20.0F, 97.0F, 30.0F, 40.0F, 96.0F, 222.0F};
        const float expected_x[] = {777.0F, 3.0F, 2.0F, 5.0F, 4.0F, 666.0F};
        const float expected_b[] = {-1.0F, 2.0F, 6.0F, -30.0F, 6.0F, 12.0F, -60.0F,
                                    40.0F, 100.0F, -90.0F, 120.0F, 200.0F, -120.0F, -2.0F};

        cblas_sdgmm_batch('L', 2, 2, a_buf + 1, 3, x_buf + 1, -1, b_buf + 1, 3, 2);
        ASSERT_TRUE(compare_float_array(a_buf, expected_a, 14, 0.0F), "cblas_sdgmm_batch subset A unchanged");
        ASSERT_TRUE(compare_float_array(x_buf, expected_x, 6, 0.0F), "cblas_sdgmm_batch offset X unchanged");
        ASSERT_TRUE(compare_float_array(b_buf, expected_b, 14, 1.0E-6F), "cblas_sdgmm_batch offset output");
    }

    TEST_CASE("right batch updates every matrix");
    {
        const float a[] = {1.0F, 2.0F, 3.0F, 4.0F, 10.0F, 20.0F, 30.0F, 40.0F};
        const float x[] = {5.0F, 7.0F, 2.0F, 3.0F};
        float b[8] = {0.0F};
        const float expected[] = {5.0F, 10.0F, 21.0F, 28.0F, 20.0F, 40.0F, 90.0F, 120.0F};

        cblas_sdgmm_batch('R', 2, 2, a, 2, x, 1, b, 2, 2);
        ASSERT_TRUE(compare_float_array(b, expected, 8, 1.0E-6F), "cblas_sdgmm_batch right batches");
    }

    TEST_CASE("special IEEE values propagate through outputs");
    {
        const float a[] = {1.0F, 2.0F};
        const float x[] = {(float)NAN, (float)INFINITY};
        float b[] = {0.0F, 0.0F};
        const float expected[] = {(float)NAN, (float)INFINITY};

        cblas_sdgmm_batch('R', 1, 1, a, 1, x, 1, b, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(b, expected, 2, 0.0F), "cblas_sdgmm_batch IEEE outputs");
    }

    TEST_CASE("invalid side quick return leaves output unchanged");
    {
        const float a[] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
        const float x[] = {1.0F, 2.0F, 3.0F, 4.0F};
        float b[] = {(float)NAN, -0.0F, 1.0F, -1.0F, (float)INFINITY, (float)-INFINITY, 5.0F, 6.0F};
        const float expected[] = {(float)NAN, -0.0F, 1.0F, -1.0F, (float)INFINITY, (float)-INFINITY, 5.0F, 6.0F};

        cblas_sdgmm_batch('Q', 2, 2, a, 2, x, 1, b, 2, 2);
        ASSERT_TRUE(compare_float_array_ieee(b, expected, 8, 0.0F), "cblas_sdgmm_batch invalid side");
    }

    TEST_CASE("batch_count zero quick return with NULL inputs leaves output unchanged");
    {
        float b[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};
        const float expected[] = {(float)NAN, -0.0F, (float)INFINITY, 3.0F};

        cblas_sdgmm_batch('L', 2, 2, NULL, 2, NULL, 1, b, 2, 0);
        ASSERT_TRUE(compare_float_array_ieee(b, expected, 4, 0.0F), "cblas_sdgmm_batch zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_sdgmm_batch_basic();
    print_test_summary("cblas_sdgmm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}