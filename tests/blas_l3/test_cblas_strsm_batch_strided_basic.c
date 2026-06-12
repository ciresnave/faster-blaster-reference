#include "../test_common.h"

extern void cblas_strsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                                      float alpha, const float *a, int lda, long long stridea,
                                      float *b, int ldb, long long strideb, int batch_count);

static void test_cblas_strsm_batch_strided_basic(void) {
    TEST_SUITE("cblas_strsm_batch_strided basic");

    TEST_CASE("unit systems solve every batch");
    {
        float a[] = {2.0F, 4.0F};
        float b[] = {8.0F, 12.0F};
        const float expected[] = {4.0F, 3.0F};

        cblas_strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0F, a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_float_array(b, expected, 2, 1.0E-6F), "cblas_strsm_batch_strided unit results");
    }

    TEST_CASE("explicit stride windows keep guards unchanged");
    {
        float a[] = {2.0F, 91.0F, 92.0F, 4.0F, 81.0F, 82.0F};
        float b[] = {8.0F, 71.0F, 72.0F, 12.0F, 61.0F, 62.0F};
        const float expected_a[] = {2.0F, 91.0F, 92.0F, 4.0F, 81.0F, 82.0F};
        const float expected_b[] = {4.0F, 71.0F, 72.0F, 3.0F, 61.0F, 62.0F};

        cblas_strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0F, a, 1, 3, b, 1, 3, 2);
        ASSERT_TRUE(compare_float_array(a, expected_a, 6, 0.0F),
                    "cblas_strsm_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_float_array(b, expected_b, 6, 1.0E-6F),
                    "cblas_strsm_batch_strided subset B");
    }

    TEST_CASE("special IEEE values propagate through every batch");
    {
        float a[] = {1.0F, 1.0F};
        float b[] = {(float)NAN, (float)INFINITY};
        const float expected[] = {(float)NAN, (float)INFINITY};

        cblas_strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0F, a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(b, expected, 2, 0.0F),
                    "cblas_strsm_batch_strided IEEE values");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        float b[] = {(float)NAN, (float)-INFINITY};
        const float expected[] = {0.0F, 0.0F};

        cblas_strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 0.0F, NULL, 1, 0, b, 1, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(b, expected, 2, 0.0F),
                    "cblas_strsm_batch_strided alpha zero");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        float a[] = {2.0F, 4.0F};
        float b[] = {(float)NAN, -0.0F};
        const float expected[] = {(float)NAN, -0.0F};

        cblas_strsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0F, a, 1, 1, b, 1, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(b, expected, 2, 0.0F),
                    "cblas_strsm_batch_strided zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_strsm_batch_strided_basic();
    print_test_summary("cblas_strsm_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
