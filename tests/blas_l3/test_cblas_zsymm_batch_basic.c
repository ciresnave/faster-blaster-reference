#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zsymm_batch(char side, char uplo, int m, int n, double _Complex alpha,
                              const double _Complex **a, int lda, const double _Complex **b, int ldb,
                              double _Complex beta, double _Complex **c, int ldc, int batch_count);

static void test_cblas_zsymm_batch_basic(void) {
    TEST_SUITE("cblas_zsymm_batch basic");

    TEST_CASE("right-side symmetric multiplies every batch");
    {
        double _Complex a0[] = {zc(2.0, 0.0), zc(1.0, 0.0), zc(1.0, 0.0), zc(3.0, 0.0)};
        double _Complex a1[] = {zc(4.0, 0.0), zc(-1.0, 0.0), zc(-1.0, 0.0), zc(5.0, 0.0)};
        double _Complex b0[] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
        double _Complex b1[] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
        double _Complex c0[] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
        double _Complex c1[] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
        const double _Complex expected0[] = {zc(2.0, 0.0), zc(1.0, 0.0), zc(1.0, 0.0), zc(3.0, 0.0)};
        const double _Complex expected1[] = {zc(4.0, 0.0), zc(-1.0, 0.0), zc(-1.0, 0.0), zc(5.0, 0.0)};
        const double _Complex *ap[] = {a0, a1};
        const double _Complex *bp[] = {b0, b1};
        double _Complex *cp[] = {c0, c1};

        cblas_zsymm_batch('R', 'U', 2, 2, zc(1.0, 0.0), ap, 2, bp, 2, zc(0.0, 0.0), cp, 2, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c0, expected0, 4, 1.0E-12), "cblas_zsymm_batch right batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(c1, expected1, 4, 1.0E-12), "cblas_zsymm_batch right batch1");
    }

    TEST_CASE("embedded subset pointer windows keep guards unchanged");
    {
        double _Complex a0[] = {zc(9.0, 0.0), zc(2.0, 0.0), zc(8.0, 0.0)};
        double _Complex a1[] = {zc(7.0, 0.0), zc(4.0, 0.0), zc(6.0, 0.0)};
        double _Complex b0[] = {zc(5.0, 5.0), zc(3.0, 1.0), zc(4.0, 4.0)};
        double _Complex b1[] = {zc(3.0, 3.0), zc(2.0, -1.0), zc(2.0, 2.0)};
        double _Complex c0[] = {zc(1.0, 1.0), zc(-7.0, 0.0), zc(1.0, -1.0)};
        double _Complex c1[] = {zc(-2.0, 2.0), zc(-6.0, 0.0), zc(2.0, -2.0)};
        const double _Complex expected_a0[] = {zc(9.0, 0.0), zc(2.0, 0.0), zc(8.0, 0.0)};
        const double _Complex expected_a1[] = {zc(7.0, 0.0), zc(4.0, 0.0), zc(6.0, 0.0)};
        const double _Complex expected_b0[] = {zc(5.0, 5.0), zc(3.0, 1.0), zc(4.0, 4.0)};
        const double _Complex expected_b1[] = {zc(3.0, 3.0), zc(2.0, -1.0), zc(2.0, 2.0)};
        const double _Complex expected_c0[] = {zc(1.0, 1.0), zc(6.0, 2.0), zc(1.0, -1.0)};
        const double _Complex expected_c1[] = {zc(-2.0, 2.0), zc(8.0, -4.0), zc(2.0, -2.0)};
        const double _Complex *ap[] = {a0 + 1, a1 + 1};
        const double _Complex *bp[] = {b0 + 1, b1 + 1};
        double _Complex *cp[] = {c0 + 1, c1 + 1};

        cblas_zsymm_batch('L', 'U', 1, 1, zc(1.0, 0.0), ap, 1, bp, 1, zc(0.0, 0.0), cp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a0, expected_a0, 3, 0.0), "cblas_zsymm_batch subset A0 unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(a1, expected_a1, 3, 0.0), "cblas_zsymm_batch subset A1 unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(b0, expected_b0, 3, 0.0), "cblas_zsymm_batch subset B0 unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(b1, expected_b1, 3, 0.0), "cblas_zsymm_batch subset B1 unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(c0, expected_c0, 3, 1.0E-12), "cblas_zsymm_batch subset C0");
        ASSERT_TRUE(compare_complex_double_array_ieee(c1, expected_c1, 3, 1.0E-12), "cblas_zsymm_batch subset C1");
    }

    TEST_CASE("special IEEE values survive zero-batch quick returns");
    {
        double _Complex a0[] = {zc((double)INFINITY, 0.0)};
        double _Complex a1[] = {zc((double)-INFINITY, 0.0)};
        double _Complex b0[] = {zc(3.0, 1.0)};
        double _Complex b1[] = {zc(2.0, -1.0)};
        double _Complex c0[] = {zc((double)NAN, 1.0)};
        double _Complex c1[] = {zc((double)INFINITY, (double)-INFINITY)};
        const double _Complex expected0[] = {zc((double)NAN, 1.0)};
        const double _Complex expected1[] = {zc((double)INFINITY, (double)-INFINITY)};
        const double _Complex *ap[] = {a0, a1};
        const double _Complex *bp[] = {b0, b1};
        double _Complex *cp[] = {c0, c1};

        cblas_zsymm_batch('L', 'U', 1, 1, zc(1.0, 0.0), ap, 1, bp, 1, zc(0.0, 0.0), cp, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c0, expected0, 1, 0.0), "cblas_zsymm_batch IEEE batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(c1, expected1, 1, 0.0), "cblas_zsymm_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales C without input batches");
    {
        double _Complex c0[] = {zc(3.0, 1.0)};
        double _Complex c1[] = {zc(-4.0, 2.0)};
        const double _Complex expected0[] = {zc(6.0, 2.0)};
        const double _Complex expected1[] = {zc(-8.0, 4.0)};
        double _Complex *cp[] = {c0, c1};

        cblas_zsymm_batch('L', 'U', 1, 1, zc(0.0, 0.0), NULL, 1, NULL, 1, zc(2.0, 0.0), cp, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c0, expected0, 1, 1.0E-12), "cblas_zsymm_batch alpha zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(c1, expected1, 1, 1.0E-12), "cblas_zsymm_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves C unchanged");
    {
        double _Complex a0[] = {zc(3.0, 0.0)};
        double _Complex a1[] = {zc(2.0, 0.0)};
        double _Complex b0[] = {zc(4.0, 0.0)};
        double _Complex b1[] = {zc(5.0, 0.0)};
        double _Complex c0[] = {zc((double)NAN, 1.0)};
        double _Complex c1[] = {zc(-0.0, 2.0)};
        const double _Complex expected0[] = {zc((double)NAN, 1.0)};
        const double _Complex expected1[] = {zc(-0.0, 2.0)};
        const double _Complex *ap[] = {a0, a1};
        const double _Complex *bp[] = {b0, b1};
        double _Complex *cp[] = {c0, c1};

        cblas_zsymm_batch('L', 'U', 1, 1, zc(1.0, 0.0), ap, 1, bp, 1, zc(0.0, 0.0), cp, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c0, expected0, 1, 0.0), "cblas_zsymm_batch zero batch0");
        ASSERT_TRUE(compare_complex_double_array_ieee(c1, expected1, 1, 0.0), "cblas_zsymm_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_zsymm_batch_basic();
    print_test_summary("cblas_zsymm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
