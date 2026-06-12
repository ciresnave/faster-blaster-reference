#include "../test_common.h"

extern void cblas_dtrsm_batch_strided(char side, char uplo, char trans, char diag, int m, int n,
                                      double alpha, const double *a, int lda, long long stridea,
                                      double *b, int ldb, long long strideb, int batch_count);

static void test_cblas_dtrsm_batch_strided_basic(void) {
    TEST_SUITE("cblas_dtrsm_batch_strided basic");

    TEST_CASE("unit systems solve every batch");
    {
        double a[] = {2.0, 4.0};
        double b[] = {8.0, 12.0};
        const double expected[] = {4.0, 3.0};

        cblas_dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0, a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_double_array(b, expected, 2, 1.0E-12), "cblas_dtrsm_batch_strided unit results");
    }

    TEST_CASE("explicit stride windows keep guards unchanged");
    {
        double a[] = {2.0, 91.0, 92.0, 4.0, 81.0, 82.0};
        double b[] = {8.0, 71.0, 72.0, 12.0, 61.0, 62.0};
        const double expected_a[] = {2.0, 91.0, 92.0, 4.0, 81.0, 82.0};
        const double expected_b[] = {4.0, 71.0, 72.0, 3.0, 61.0, 62.0};

        cblas_dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0, a, 1, 3, b, 1, 3, 2);
        ASSERT_TRUE(compare_double_array(a, expected_a, 6, 0.0),
                    "cblas_dtrsm_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_double_array(b, expected_b, 6, 1.0E-12),
                    "cblas_dtrsm_batch_strided subset B");
    }

    TEST_CASE("special IEEE values propagate through every batch");
    {
        double a[] = {1.0, 1.0};
        double b[] = {(double)NAN, (double)INFINITY};
        const double expected[] = {(double)NAN, (double)INFINITY};

        cblas_dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0, a, 1, 1, b, 1, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(b, expected, 2, 0.0),
                    "cblas_dtrsm_batch_strided IEEE values");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        double b[] = {(double)NAN, (double)-INFINITY};
        const double expected[] = {0.0, 0.0};

        cblas_dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 0.0, NULL, 1, 0, b, 1, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(b, expected, 2, 0.0),
                    "cblas_dtrsm_batch_strided alpha zero");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        double a[] = {2.0, 4.0};
        double b[] = {(double)NAN, -0.0};
        const double expected[] = {(double)NAN, -0.0};

        cblas_dtrsm_batch_strided('L', 'U', 'N', 'N', 1, 1, 1.0, a, 1, 1, b, 1, 1, 0);
        ASSERT_TRUE(compare_double_array_ieee(b, expected, 2, 0.0),
                    "cblas_dtrsm_batch_strided zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_dtrsm_batch_strided_basic();
    print_test_summary("cblas_dtrsm_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
