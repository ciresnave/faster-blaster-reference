#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_ctrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                                      float _Complex alpha, const float _Complex *a, int lda,
                                      long long stridea, float _Complex *b, int ldb,
                                      long long strideb, int batch_count);

static void test_cblas_ctrsm_batch_strided_basic(void) {
    TEST_SUITE("cblas_ctrsm_batch_strided basic");

    TEST_CASE("unit systems solve every batch");
    {
        float _Complex a[] = {fc(2.0F, 0.0F), fc(4.0F, 0.0F)};
        float _Complex b[] = {fc(6.0F, 4.0F), fc(8.0F, -4.0F)};
        const float _Complex expected[] = {fc(3.0F, 2.0F), fc(2.0F, -1.0F)};

        cblas_ctrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, fc(1.0F, 0.0F), a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 2, 1.0E-6F),
                    "cblas_ctrsm_batch_strided unit results");
    }

    TEST_CASE("explicit stride windows keep guards unchanged");
    {
        float _Complex a[] = {
            fc(2.0F, 0.0F), fc(9.0F, 1.0F), fc(8.0F, 2.0F),
            fc(4.0F, 0.0F), fc(7.0F, 3.0F), fc(6.0F, 4.0F)
        };
        float _Complex b[] = {
            fc(6.0F, 4.0F), fc(5.0F, 5.0F), fc(4.0F, 4.0F),
            fc(8.0F, -4.0F), fc(3.0F, 3.0F), fc(2.0F, 2.0F)
        };
        const float _Complex expected_a[] = {
            fc(2.0F, 0.0F), fc(9.0F, 1.0F), fc(8.0F, 2.0F),
            fc(4.0F, 0.0F), fc(7.0F, 3.0F), fc(6.0F, 4.0F)
        };
        const float _Complex expected_b[] = {
            fc(3.0F, 2.0F), fc(5.0F, 5.0F), fc(4.0F, 4.0F),
            fc(2.0F, -1.0F), fc(3.0F, 3.0F), fc(2.0F, 2.0F)
        };

        cblas_ctrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, fc(1.0F, 0.0F), a, 1, 3, b, 1, 3, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a, expected_a, 6, 0.0F),
                    "cblas_ctrsm_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected_b, 6, 1.0E-6F),
                    "cblas_ctrsm_batch_strided subset B");
    }

    TEST_CASE("conjugate transpose solve keeps finite batches stable");
    {
        float _Complex a[] = {fc(1.0F, 0.0F), fc(1.0F, 0.0F)};
        float _Complex b[] = {fc(2.0F, -1.0F), fc(-3.0F, 4.0F)};
        const float _Complex expected[] = {fc(2.0F, -1.0F), fc(-3.0F, 4.0F)};

        cblas_ctrsm_batch_strided('L', 'U', 'C', 'N', 1, 1, fc(1.0F, 0.0F), a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 2, 0.0F),
                    "cblas_ctrsm_batch_strided transpose values");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        float _Complex b[] = {fc((float)NAN, (float)-INFINITY), fc((float)INFINITY, -0.0F)};
        const float _Complex expected[] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F)};

        cblas_ctrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, fc(0.0F, 0.0F), NULL, 1, 0, b, 1, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 2, 0.0F),
                    "cblas_ctrsm_batch_strided alpha zero");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        float _Complex a[] = {fc(2.0F, 0.0F), fc(4.0F, 0.0F)};
        float _Complex b[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F)};
        const float _Complex expected[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F)};

        cblas_ctrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, fc(1.0F, 0.0F), a, 1, 1, b, 1, 1, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 2, 0.0F),
                    "cblas_ctrsm_batch_strided zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_ctrsm_batch_strided_basic();
    print_test_summary("cblas_ctrsm_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
