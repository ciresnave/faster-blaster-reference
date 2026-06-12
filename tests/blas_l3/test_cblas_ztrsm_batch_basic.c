#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_ztrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                              double _Complex alpha, const double _Complex **a, int lda,
                              double _Complex **b, int ldb, int batch_count);

static void test_cblas_ztrsm_batch_basic(void) {
    TEST_SUITE("cblas_ztrsm_batch basic");

    TEST_CASE("unit systems solve every batch");
    {
        double _Complex a0[] = {zc(2.0, 0.0)};
        double _Complex a1[] = {zc(4.0, 0.0)};
        double _Complex b0[] = {zc(6.0, 4.0)};
        double _Complex b1[] = {zc(8.0, -4.0)};
        const double _Complex expected0[] = {zc(3.0, 2.0)};
        const double _Complex expected1[] = {zc(2.0, -1.0)};
        const double _Complex *ap[] = {a0, a1};
        double _Complex *bp[] = {b0, b1};

        cblas_ztrsm_batch('L', 'U', 'N', 'N', 1, 1, zc(1.0, 0.0), ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b0, expected0, 1, 1.0E-12), "cblas_ztrsm_batch unit batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(b1, expected1, 1, 1.0E-12), "cblas_ztrsm_batch unit batch1");
    }

    TEST_CASE("embedded subset pointer windows keep guards unchanged");
    {
        double _Complex a0[] = {zc(9.0, 0.0), zc(2.0, 0.0), zc(8.0, 0.0)};
        double _Complex a1[] = {zc(7.0, 0.0), zc(4.0, 0.0), zc(6.0, 0.0)};
        double _Complex b0[] = {zc(5.0, 5.0), zc(6.0, 4.0), zc(4.0, 4.0)};
        double _Complex b1[] = {zc(3.0, 3.0), zc(8.0, -4.0), zc(2.0, 2.0)};
        const double _Complex expected_a0[] = {zc(9.0, 0.0), zc(2.0, 0.0), zc(8.0, 0.0)};
        const double _Complex expected_a1[] = {zc(7.0, 0.0), zc(4.0, 0.0), zc(6.0, 0.0)};
        const double _Complex expected_b0[] = {zc(5.0, 5.0), zc(3.0, 2.0), zc(4.0, 4.0)};
        const double _Complex expected_b1[] = {zc(3.0, 3.0), zc(2.0, -1.0), zc(2.0, 2.0)};
        const double _Complex *ap[] = {a0 + 1, a1 + 1};
        double _Complex *bp[] = {b0 + 1, b1 + 1};

        cblas_ztrsm_batch('L', 'U', 'N', 'N', 1, 1, zc(1.0, 0.0), ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a0, expected_a0, 3, 0.0), "cblas_ztrsm_batch subset A0 unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(a1, expected_a1, 3, 0.0), "cblas_ztrsm_batch subset A1 unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(b0, expected_b0, 3, 1.0E-12), "cblas_ztrsm_batch subset B0");
        ASSERT_TRUE(compare_complex_double_array_ieee(b1, expected_b1, 3, 1.0E-12), "cblas_ztrsm_batch subset B1");
    }

    TEST_CASE("transpose solve keeps finite complex batches stable");
    {
        double _Complex a0[] = {zc(1.0, 0.0)};
        double _Complex a1[] = {zc(1.0, 0.0)};
        double _Complex b0[] = {zc(2.0, -1.0)};
        double _Complex b1[] = {zc(-3.0, 4.0)};
        const double _Complex expected0[] = {zc(2.0, -1.0)};
        const double _Complex expected1[] = {zc(-3.0, 4.0)};
        const double _Complex *ap[] = {a0, a1};
        double _Complex *bp[] = {b0, b1};

        cblas_ztrsm_batch('L', 'U', 'T', 'N', 1, 1, zc(1.0, 0.0), ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b0, expected0, 1, 0.0), "cblas_ztrsm_batch transpose batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(b1, expected1, 1, 0.0), "cblas_ztrsm_batch transpose batch1");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        double _Complex b0[] = {zc((double)NAN, (double)-INFINITY)};
        double _Complex b1[] = {zc((double)INFINITY, -0.0)};
        const double _Complex expected0[] = {zc(0.0, 0.0)};
        const double _Complex expected1[] = {zc(0.0, 0.0)};
        double _Complex *bp[] = {b0, b1};

        cblas_ztrsm_batch('L', 'U', 'N', 'N', 1, 1, zc(0.0, 0.0), NULL, 1, bp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b0, expected0, 1, 0.0), "cblas_ztrsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(b1, expected1, 1, 0.0), "cblas_ztrsm_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        double _Complex a0[] = {zc(2.0, 0.0)};
        double _Complex a1[] = {zc(4.0, 0.0)};
        double _Complex b0[] = {zc((double)NAN, 1.0)};
        double _Complex b1[] = {zc(-0.0, 2.0)};
        const double _Complex expected0[] = {zc((double)NAN, 1.0)};
        const double _Complex expected1[] = {zc(-0.0, 2.0)};
        const double _Complex *ap[] = {a0, a1};
        double _Complex *bp[] = {b0, b1};

        cblas_ztrsm_batch('L', 'U', 'N', 'N', 1, 1, zc(1.0, 0.0), ap, 1, bp, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(b0, expected0, 1, 0.0), "cblas_ztrsm_batch zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(b1, expected1, 1, 0.0), "cblas_ztrsm_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_ztrsm_batch_basic();
    print_test_summary("cblas_ztrsm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
