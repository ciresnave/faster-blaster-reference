#include "../test_common.h"

extern void cblas_dsymm_batch(char side, char uplo, int m, int n, double alpha,
                              const double **a, int lda, const double **b, int ldb,
                              double beta, double **c, int ldc, int batch_count);

static void test_cblas_dsymm_batch_basic(void) {
    TEST_SUITE("cblas_dsymm_batch basic");

    TEST_CASE("right-side symmetric multiplies every batch");
    {
        double a0[] = {2.0, 1.0, 1.0, 3.0};
        double a1[] = {4.0, -1.0, -1.0, 5.0};
        double b0[] = {1.0, 0.0, 0.0, 1.0};
        double b1[] = {1.0, 0.0, 0.0, 1.0};
        double c0[] = {0.0, 0.0, 0.0, 0.0};
        double c1[] = {0.0, 0.0, 0.0, 0.0};
        const double expected0[] = {2.0, 1.0, 1.0, 3.0};
        const double expected1[] = {4.0, -1.0, -1.0, 5.0};
        const double *ap[] = {a0, a1};
        const double *bp[] = {b0, b1};
        double *cp[] = {c0, c1};

        cblas_dsymm_batch('R', 'U', 2, 2, 1.0, ap, 2, bp, 2, 0.0, cp, 2, 2);
        ASSERT_TRUE(compare_double_array(c0, expected0, 4, 1.0E-12), "cblas_dsymm_batch right batch0");
        ASSERT_TRUE(compare_double_array(c1, expected1, 4, 1.0E-12), "cblas_dsymm_batch right batch1");
    }

    TEST_CASE("embedded subset pointer windows keep guards unchanged");
    {
        double a0[] = {99.0, 3.0, 98.0};
        double a1[] = {97.0, 2.0, 96.0};
        double b0[] = {55.0, 4.0, 44.0};
        double b1[] = {33.0, 5.0, 22.0};
        double c0[] = {11.0, -7.0, 10.0};
        double c1[] = {9.0, -6.0, 8.0};
        const double expected_a0[] = {99.0, 3.0, 98.0};
        const double expected_a1[] = {97.0, 2.0, 96.0};
        const double expected_b0[] = {55.0, 4.0, 44.0};
        const double expected_b1[] = {33.0, 5.0, 22.0};
        const double expected_c0[] = {11.0, 12.0, 10.0};
        const double expected_c1[] = {9.0, 10.0, 8.0};
        const double *ap[] = {a0 + 1, a1 + 1};
        const double *bp[] = {b0 + 1, b1 + 1};
        double *cp[] = {c0 + 1, c1 + 1};

        cblas_dsymm_batch('L', 'U', 1, 1, 1.0, ap, 1, bp, 1, 0.0, cp, 1, 2);
        ASSERT_TRUE(compare_double_array(a0, expected_a0, 3, 0.0), "cblas_dsymm_batch subset A0 unchanged");
        ASSERT_TRUE(compare_double_array(a1, expected_a1, 3, 0.0), "cblas_dsymm_batch subset A1 unchanged");
        ASSERT_TRUE(compare_double_array(b0, expected_b0, 3, 0.0), "cblas_dsymm_batch subset B0 unchanged");
        ASSERT_TRUE(compare_double_array(b1, expected_b1, 3, 0.0), "cblas_dsymm_batch subset B1 unchanged");
        ASSERT_TRUE(compare_double_array(c0, expected_c0, 3, 1.0E-12), "cblas_dsymm_batch subset C0");
        ASSERT_TRUE(compare_double_array(c1, expected_c1, 3, 1.0E-12), "cblas_dsymm_batch subset C1");
    }

    TEST_CASE("special IEEE values propagate through every batch multiply");
    {
        double a0[] = {1.0};
        double a1[] = {1.0};
        double b0[] = {(double)NAN};
        double b1[] = {(double)INFINITY};
        double c0[] = {0.0};
        double c1[] = {0.0};
        const double expected0[] = {(double)NAN};
        const double expected1[] = {(double)INFINITY};
        const double *ap[] = {a0, a1};
        const double *bp[] = {b0, b1};
        double *cp[] = {c0, c1};

        cblas_dsymm_batch('L', 'U', 1, 1, 1.0, ap, 1, bp, 1, 0.0, cp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(c0, expected0, 1, 0.0), "cblas_dsymm_batch IEEE batch0");
        ASSERT_TRUE(compare_double_array_ieee(c1, expected1, 1, 0.0), "cblas_dsymm_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales C without input batches");
    {
        double c0[] = {3.0};
        double c1[] = {-4.0};
        const double expected0[] = {6.0};
        const double expected1[] = {-8.0};
        double *cp[] = {c0, c1};

        cblas_dsymm_batch('L', 'U', 1, 1, 0.0, NULL, 1, NULL, 1, 2.0, cp, 1, 2);
        ASSERT_TRUE(compare_double_array(c0, expected0, 1, 1.0E-12), "cblas_dsymm_batch alpha zero batch0");
        ASSERT_TRUE(compare_double_array(c1, expected1, 1, 1.0E-12), "cblas_dsymm_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves C unchanged");
    {
        double a0[] = {3.0};
        double a1[] = {2.0};
        double b0[] = {4.0};
        double b1[] = {5.0};
        double c0[] = {(double)NAN};
        double c1[] = {-0.0};
        const double expected0[] = {(double)NAN};
        const double expected1[] = {-0.0};
        const double *ap[] = {a0, a1};
        const double *bp[] = {b0, b1};
        double *cp[] = {c0, c1};

        cblas_dsymm_batch('L', 'U', 1, 1, 1.0, ap, 1, bp, 1, 0.0, cp, 1, 0);
        ASSERT_TRUE(compare_double_array_ieee(c0, expected0, 1, 0.0), "cblas_dsymm_batch zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(c1, expected1, 1, 0.0), "cblas_dsymm_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_dsymm_batch_basic();
    print_test_summary("cblas_dsymm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
