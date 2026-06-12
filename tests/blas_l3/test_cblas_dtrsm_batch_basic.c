#include "../test_common.h"

extern void cblas_dtrsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                              double alpha, const double **a, int lda, double **b, int ldb,
                              int batch_count);

static void test_cblas_dtrsm_batch_basic(void) {
    TEST_SUITE("cblas_dtrsm_batch basic");

    TEST_CASE("unit systems solve every batch");
    {
        double a0[] = {2.0};
        double a1[] = {4.0};
        double b0[] = {8.0};
        double b1[] = {12.0};
        const double expected0[] = {4.0};
        const double expected1[] = {3.0};
        const double *ap[] = {a0, a1};
        double *bp[] = {b0, b1};

        cblas_dtrsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0, ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_double_array(b0, expected0, 1, 1.0E-12), "cblas_dtrsm_batch unit batch0");
        ASSERT_TRUE(compare_double_array(b1, expected1, 1, 1.0E-12), "cblas_dtrsm_batch unit batch1");
    }

    TEST_CASE("embedded subset pointer windows keep guards unchanged");
    {
        double a0[] = {99.0, 2.0, 98.0};
        double a1[] = {97.0, 4.0, 96.0};
        double b0[] = {55.0, 8.0, 44.0};
        double b1[] = {33.0, 12.0, 22.0};
        const double expected_a0[] = {99.0, 2.0, 98.0};
        const double expected_a1[] = {97.0, 4.0, 96.0};
        const double expected_b0[] = {55.0, 4.0, 44.0};
        const double expected_b1[] = {33.0, 3.0, 22.0};
        const double *ap[] = {a0 + 1, a1 + 1};
        double *bp[] = {b0 + 1, b1 + 1};

        cblas_dtrsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0, ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_double_array(a0, expected_a0, 3, 0.0), "cblas_dtrsm_batch subset A0 unchanged");
        ASSERT_TRUE(compare_double_array(a1, expected_a1, 3, 0.0), "cblas_dtrsm_batch subset A1 unchanged");
        ASSERT_TRUE(compare_double_array(b0, expected_b0, 3, 1.0E-12), "cblas_dtrsm_batch subset B0");
        ASSERT_TRUE(compare_double_array(b1, expected_b1, 3, 1.0E-12), "cblas_dtrsm_batch subset B1");
    }

    TEST_CASE("special IEEE values propagate through the batch solve");
    {
        double a0[] = {1.0};
        double a1[] = {1.0};
        double b0[] = {(double)NAN};
        double b1[] = {(double)INFINITY};
        const double expected0[] = {(double)NAN};
        const double expected1[] = {(double)INFINITY};
        const double *ap[] = {a0, a1};
        double *bp[] = {b0, b1};

        cblas_dtrsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0, ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(b0, expected0, 1, 0.0), "cblas_dtrsm_batch IEEE batch0");
        ASSERT_TRUE(compare_double_array_ieee(b1, expected1, 1, 0.0), "cblas_dtrsm_batch IEEE batch1");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        double b0[] = {(double)NAN};
        double b1[] = {(double)-INFINITY};
        const double expected0[] = {0.0};
        const double expected1[] = {0.0};
        double *bp[] = {b0, b1};

        cblas_dtrsm_batch('L', 'U', 'N', 'N', 1, 1, 0.0, NULL, 1, bp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(b0, expected0, 1, 0.0), "cblas_dtrsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(b1, expected1, 1, 0.0), "cblas_dtrsm_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        double a0[] = {2.0};
        double a1[] = {4.0};
        double b0[] = {(double)NAN};
        double b1[] = {-0.0};
        const double expected0[] = {(double)NAN};
        const double expected1[] = {-0.0};
        const double *ap[] = {a0, a1};
        double *bp[] = {b0, b1};

        cblas_dtrsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0, ap, 1, bp, 1, 0);
        ASSERT_TRUE(compare_double_array_ieee(b0, expected0, 1, 0.0), "cblas_dtrsm_batch zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(b1, expected1, 1, 0.0), "cblas_dtrsm_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_dtrsm_batch_basic();
    print_test_summary("cblas_dtrsm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
