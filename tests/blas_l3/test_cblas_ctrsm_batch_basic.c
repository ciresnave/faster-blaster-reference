#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_ctrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                              float _Complex alpha, const float _Complex **a, int lda,
                              float _Complex **b, int ldb, int batch_count);

static void test_cblas_ctrsm_batch_basic(void) {
    TEST_SUITE("cblas_ctrsm_batch basic");

    TEST_CASE("unit systems solve every batch");
    {
        float _Complex a0[] = {fc(2.0F, 0.0F)};
        float _Complex a1[] = {fc(4.0F, 0.0F)};
        float _Complex b0[] = {fc(6.0F, 4.0F)};
        float _Complex b1[] = {fc(8.0F, -4.0F)};
        const float _Complex expected0[] = {fc(3.0F, 2.0F)};
        const float _Complex expected1[] = {fc(2.0F, -1.0F)};
        const float _Complex *ap[] = {a0, a1};
        float _Complex *bp[] = {b0, b1};

        cblas_ctrsm_batch('L', 'U', 'N', 'N', 1, 1, fc(1.0F, 0.0F), ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b0, expected0, 1, 1.0E-6F), "cblas_ctrsm_batch unit batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(b1, expected1, 1, 1.0E-6F), "cblas_ctrsm_batch unit batch1");
    }

    TEST_CASE("embedded subset pointer windows keep guards unchanged");
    {
        float _Complex a0[] = {fc(9.0F, 0.0F), fc(2.0F, 0.0F), fc(8.0F, 0.0F)};
        float _Complex a1[] = {fc(7.0F, 0.0F), fc(4.0F, 0.0F), fc(6.0F, 0.0F)};
        float _Complex b0[] = {fc(5.0F, 5.0F), fc(6.0F, 4.0F), fc(4.0F, 4.0F)};
        float _Complex b1[] = {fc(3.0F, 3.0F), fc(8.0F, -4.0F), fc(2.0F, 2.0F)};
        const float _Complex expected_a0[] = {fc(9.0F, 0.0F), fc(2.0F, 0.0F), fc(8.0F, 0.0F)};
        const float _Complex expected_a1[] = {fc(7.0F, 0.0F), fc(4.0F, 0.0F), fc(6.0F, 0.0F)};
        const float _Complex expected_b0[] = {fc(5.0F, 5.0F), fc(3.0F, 2.0F), fc(4.0F, 4.0F)};
        const float _Complex expected_b1[] = {fc(3.0F, 3.0F), fc(2.0F, -1.0F), fc(2.0F, 2.0F)};
        const float _Complex *ap[] = {a0 + 1, a1 + 1};
        float _Complex *bp[] = {b0 + 1, b1 + 1};

        cblas_ctrsm_batch('L', 'U', 'N', 'N', 1, 1, fc(1.0F, 0.0F), ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a0, expected_a0, 3, 0.0F), "cblas_ctrsm_batch subset A0 unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(a1, expected_a1, 3, 0.0F), "cblas_ctrsm_batch subset A1 unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(b0, expected_b0, 3, 1.0E-6F), "cblas_ctrsm_batch subset B0");
        ASSERT_TRUE(compare_complex_float_array_ieee(b1, expected_b1, 3, 1.0E-6F), "cblas_ctrsm_batch subset B1");
    }

    TEST_CASE("transpose solve keeps finite complex batches stable");
    {
        float _Complex a0[] = {fc(1.0F, 0.0F)};
        float _Complex a1[] = {fc(1.0F, 0.0F)};
        float _Complex b0[] = {fc(2.0F, -1.0F)};
        float _Complex b1[] = {fc(-3.0F, 4.0F)};
        const float _Complex expected0[] = {fc(2.0F, -1.0F)};
        const float _Complex expected1[] = {fc(-3.0F, 4.0F)};
        const float _Complex *ap[] = {a0, a1};
        float _Complex *bp[] = {b0, b1};

        cblas_ctrsm_batch('L', 'U', 'T', 'N', 1, 1, fc(1.0F, 0.0F), ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b0, expected0, 1, 0.0F), "cblas_ctrsm_batch transpose batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(b1, expected1, 1, 0.0F), "cblas_ctrsm_batch transpose batch1");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        float _Complex b0[] = {fc((float)NAN, (float)-INFINITY)};
        float _Complex b1[] = {fc((float)INFINITY, -0.0F)};
        const float _Complex expected0[] = {fc(0.0F, 0.0F)};
        const float _Complex expected1[] = {fc(0.0F, 0.0F)};
        float _Complex *bp[] = {b0, b1};

        cblas_ctrsm_batch('L', 'U', 'N', 'N', 1, 1, fc(0.0F, 0.0F), NULL, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b0, expected0, 1, 0.0F), "cblas_ctrsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(b1, expected1, 1, 0.0F), "cblas_ctrsm_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        float _Complex a0[] = {fc(2.0F, 0.0F)};
        float _Complex a1[] = {fc(4.0F, 0.0F)};
        float _Complex b0[] = {fc((float)NAN, 1.0F)};
        float _Complex b1[] = {fc(-0.0F, 2.0F)};
        const float _Complex expected0[] = {fc((float)NAN, 1.0F)};
        const float _Complex expected1[] = {fc(-0.0F, 2.0F)};
        const float _Complex *ap[] = {a0, a1};
        float _Complex *bp[] = {b0, b1};

        cblas_ctrsm_batch('L', 'U', 'N', 'N', 1, 1, fc(1.0F, 0.0F), ap, 1, bp, 1, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(b0, expected0, 1, 0.0F), "cblas_ctrsm_batch zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(b1, expected1, 1, 0.0F), "cblas_ctrsm_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_ctrsm_batch_basic();
    print_test_summary("cblas_ctrsm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
