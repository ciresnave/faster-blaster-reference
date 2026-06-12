#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_ztrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                                      double _Complex alpha, const double _Complex *a, int lda,
                                      long long stridea, double _Complex *b, int ldb,
                                      long long strideb, int batch_count);

static void test_cblas_ztrsm_batch_strided_basic(void) {
    TEST_SUITE("cblas_ztrsm_batch_strided basic");

    TEST_CASE("unit systems solve every batch");
    {
        double _Complex a[] = {zc(2.0, 0.0), zc(4.0, 0.0)};
        double _Complex b[] = {zc(6.0, 4.0), zc(8.0, -4.0)};
        const double _Complex expected[] = {zc(3.0, 2.0), zc(2.0, -1.0)};

        cblas_ztrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, zc(1.0, 0.0), a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 2, 1.0E-12),
                    "cblas_ztrsm_batch_strided unit results");
    }

    TEST_CASE("explicit stride windows keep guards unchanged");
    {
        double _Complex a[] = {
            zc(2.0, 0.0), zc(9.0, 1.0), zc(8.0, 2.0),
            zc(4.0, 0.0), zc(7.0, 3.0), zc(6.0, 4.0)
        };
        double _Complex b[] = {
            zc(6.0, 4.0), zc(5.0, 5.0), zc(4.0, 4.0),
            zc(8.0, -4.0), zc(3.0, 3.0), zc(2.0, 2.0)
        };
        const double _Complex expected_a[] = {
            zc(2.0, 0.0), zc(9.0, 1.0), zc(8.0, 2.0),
            zc(4.0, 0.0), zc(7.0, 3.0), zc(6.0, 4.0)
        };
        const double _Complex expected_b[] = {
            zc(3.0, 2.0), zc(5.0, 5.0), zc(4.0, 4.0),
            zc(2.0, -1.0), zc(3.0, 3.0), zc(2.0, 2.0)
        };

        cblas_ztrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, zc(1.0, 0.0), a, 1, 3, b, 1, 3, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected_a, 6, 0.0),
                    "cblas_ztrsm_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected_b, 6, 1.0E-12),
                    "cblas_ztrsm_batch_strided subset B");
    }

    TEST_CASE("conjugate transpose solve keeps finite batches stable");
    {
        double _Complex a[] = {zc(1.0, 0.0), zc(1.0, 0.0)};
        double _Complex b[] = {zc(2.0, -1.0), zc(-3.0, 4.0)};
        const double _Complex expected[] = {zc(2.0, -1.0), zc(-3.0, 4.0)};

        cblas_ztrsm_batch_strided('L', 'U', 'C', 'N', 1, 1, zc(1.0, 0.0), a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 2, 0.0F),
                    "cblas_ztrsm_batch_strided transpose values");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        double _Complex b[] = {zc((double)NAN, (double)-INFINITY), zc((double)INFINITY, -0.0)};
        const double _Complex expected[] = {zc(0.0, 0.0), zc(0.0, 0.0)};

        cblas_ztrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, zc(0.0, 0.0), NULL, 1, 0, b, 1, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 2, 0.0F),
                    "cblas_ztrsm_batch_strided alpha zero");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        double _Complex a[] = {zc(2.0, 0.0), zc(4.0, 0.0)};
        double _Complex b[] = {zc((double)NAN, 1.0), zc(-0.0, 2.0)};
        const double _Complex expected[] = {zc((double)NAN, 1.0), zc(-0.0, 2.0)};

        cblas_ztrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, zc(1.0, 0.0), a, 1, 1, b, 1, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 2, 0.0F),
                    "cblas_ztrsm_batch_strided zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_ztrsm_batch_strided_basic();
    print_test_summary("cblas_ztrsm_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
