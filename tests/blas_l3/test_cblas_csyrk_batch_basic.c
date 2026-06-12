#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_csyrk_batch(char uplo, char trans, int n, int k, float _Complex alpha,
                              const float _Complex **a, int lda, float _Complex beta,
                              float _Complex **c, int ldc, int batch_count);

static void test_cblas_csyrk_batch_basic(void) {
    TEST_SUITE("cblas_csyrk_batch basic");

    TEST_CASE("complex squares update every batch");
    {
        float _Complex a0[] = {fc(2.0F, 1.0F)};
        float _Complex a1[] = {fc(1.0F, 2.0F)};
        float _Complex c0[] = {fc(0.0F, 0.0F)};
        float _Complex c1[] = {fc(0.0F, 0.0F)};
        const float _Complex expected0[] = {fc(3.0F, 4.0F)};
        const float _Complex expected1[] = {fc(-3.0F, 4.0F)};
        const float _Complex *ap[] = {a0, a1};
        float _Complex *cp[] = {c0, c1};

        cblas_csyrk_batch('U', 'N', 1, 1, fc(1.0F, 0.0F), ap, 1, fc(0.0F, 0.0F), cp, 1, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c0, expected0, 1, 1.0E-6F), "cblas_csyrk_batch square batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(c1, expected1, 1, 1.0E-6F), "cblas_csyrk_batch square batch1");
    }

    TEST_CASE("transposed lower updates from pointer windows keep guards unchanged");
    {
        float _Complex a0buf[] = {fc(9.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(8.0F, 0.0F)};
        float _Complex a1buf[] = {fc(7.0F, 0.0F), fc(4.0F, 0.0F), fc(5.0F, 0.0F), fc(6.0F, 0.0F)};
        float _Complex c0[] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(77.0F, 1.0F), fc(4.0F, 0.0F)};
        float _Complex c1[] = {fc(5.0F, 1.0F), fc(6.0F, -1.0F), fc(66.0F, 2.0F), fc(7.0F, 0.0F)};
        const float _Complex expected_a0[] = {fc(9.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(8.0F, 0.0F)};
        const float _Complex expected_a1[] = {fc(7.0F, 0.0F), fc(4.0F, 0.0F), fc(5.0F, 0.0F), fc(6.0F, 0.0F)};
        const float _Complex expected_c0[] = {fc(4.0F, 0.0F), fc(6.0F, 0.0F), fc(77.0F, 1.0F), fc(9.0F, 0.0F)};
        const float _Complex expected_c1[] = {fc(16.0F, 0.0F), fc(20.0F, 0.0F), fc(66.0F, 2.0F), fc(25.0F, 0.0F)};
        const float _Complex *ap[] = {a0buf + 1, a1buf + 1};
        float _Complex *cp[] = {c0, c1};

        cblas_csyrk_batch('L', 'T', 2, 1, fc(1.0F, 0.0F), ap, 1, fc(0.0F, 0.0F), cp, 2, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a0buf, expected_a0, 4, 0.0F), "cblas_csyrk_batch subset A0 unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(a1buf, expected_a1, 4, 0.0F), "cblas_csyrk_batch subset A1 unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(c0, expected_c0, 4, 1.0E-6F), "cblas_csyrk_batch subset C0");
        ASSERT_TRUE(compare_complex_float_array_ieee(c1, expected_c1, 4, 1.0E-6F), "cblas_csyrk_batch subset C1");
    }

    TEST_CASE("special IEEE values survive zero-batch quick returns");
    {
        float _Complex a0[] = {fc((float)NAN, 0.0F)};
        float _Complex a1[] = {fc((float)INFINITY, 0.0F)};
        float _Complex c0[] = {fc((float)NAN, 1.0F)};
        float _Complex c1[] = {fc((float)INFINITY, (float)-INFINITY)};
        const float _Complex expected0[] = {fc((float)NAN, 1.0F)};
        const float _Complex expected1[] = {fc((float)INFINITY, (float)-INFINITY)};
        const float _Complex *ap[] = {a0, a1};
        float _Complex *cp[] = {c0, c1};

        cblas_csyrk_batch('U', 'N', 1, 1, fc(1.0F, 0.0F), ap, 1, fc(0.0F, 0.0F), cp, 1, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c0, expected0, 1, 0.0F), "cblas_csyrk_batch IEEE batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(c1, expected1, 1, 0.0F), "cblas_csyrk_batch IEEE batch1");
    }

    TEST_CASE("k zero scales stored triangle without input batches");
    {
        float _Complex c0[] = {fc(1.0F, 1.0F), fc(-7.0F, 2.0F), fc(2.0F, -1.0F), fc(-3.0F, 0.0F)};
        float _Complex c1[] = {fc(5.0F, 1.0F), fc(8.0F, -2.0F), fc(6.0F, 2.0F), fc(7.0F, -1.0F)};
        const float _Complex expected0[] = {fc(2.0F, 2.0F), fc(-7.0F, 2.0F), fc(4.0F, -2.0F), fc(-6.0F, 0.0F)};
        const float _Complex expected1[] = {fc(10.0F, 2.0F), fc(8.0F, -2.0F), fc(12.0F, 4.0F), fc(14.0F, -2.0F)};
        float _Complex *cp[] = {c0, c1};

        cblas_csyrk_batch('U', 'N', 2, 0, fc(1.0F, 0.0F), NULL, 1, fc(2.0F, 0.0F), cp, 2, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c0, expected0, 4, 1.0E-6F), "cblas_csyrk_batch k zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(c1, expected1, 4, 1.0E-6F), "cblas_csyrk_batch k zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves C unchanged");
    {
        float _Complex a0[] = {fc(3.0F, 0.0F)};
        float _Complex a1[] = {fc(4.0F, 0.0F)};
        float _Complex c0[] = {fc(3.0F, 1.0F)};
        float _Complex c1[] = {fc(-4.0F, 2.0F)};
        const float _Complex expected0[] = {fc(3.0F, 1.0F)};
        const float _Complex expected1[] = {fc(-4.0F, 2.0F)};
        const float _Complex *ap[] = {a0, a1};
        float _Complex *cp[] = {c0, c1};

        cblas_csyrk_batch('U', 'N', 1, 1, fc(1.0F, 0.0F), ap, 1, fc(0.0F, 0.0F), cp, 1, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c0, expected0, 1, 0.0F), "cblas_csyrk_batch zero batch0");
        ASSERT_TRUE(compare_complex_float_array_ieee(c1, expected1, 1, 0.0F), "cblas_csyrk_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_csyrk_batch_basic();
    print_test_summary("cblas_csyrk_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
