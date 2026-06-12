#include "../test_common.h"

extern void cblas_dsyrk_batch(char uplo, char trans, int n, int k, double alpha,
                              const double **a, int lda, double beta, double **c, int ldc, int batch_count);

static void test_cblas_dsyrk_batch_basic(void) {
    TEST_SUITE("cblas_dsyrk_batch basic");

    TEST_CASE("upper triangle updates every batch and preserves lower guards");
    {
        double a0[] = {1.0, 2.0};
        double a1[] = {3.0, 4.0};
        double c0[] = {0.0, -7.0, 0.0, 0.0};
        double c1[] = {0.0, -8.0, 0.0, 0.0};
        const double expected0[] = {1.0, -7.0, 2.0, 4.0};
        const double expected1[] = {9.0, -8.0, 12.0, 16.0};
        const double *ap[] = {a0, a1};
        double *cp[] = {c0, c1};

        cblas_dsyrk_batch('U', 'N', 2, 1, 1.0, ap, 2, 0.0, cp, 2, 2);
        ASSERT_TRUE(compare_double_array(c0, expected0, 4, 1.0E-12), "cblas_dsyrk_batch upper batch0");
        ASSERT_TRUE(compare_double_array(c1, expected1, 4, 1.0E-12), "cblas_dsyrk_batch upper batch1");
    }

    TEST_CASE("transposed lower updates from pointer windows keep guards unchanged");
    {
        double a0buf[] = {99.0, 2.0, 3.0, 98.0};
        double a1buf[] = {97.0, 4.0, 5.0, 96.0};
        double c0[] = {1.0, 2.0, 77.0, 4.0};
        double c1[] = {5.0, 6.0, 66.0, 7.0};
        const double expected_a0[] = {99.0, 2.0, 3.0, 98.0};
        const double expected_a1[] = {97.0, 4.0, 5.0, 96.0};
        const double expected_c0[] = {4.0, 6.0, 77.0, 9.0};
        const double expected_c1[] = {16.0, 20.0, 66.0, 25.0};
        const double *ap[] = {a0buf + 1, a1buf + 1};
        double *cp[] = {c0, c1};

        cblas_dsyrk_batch('L', 'T', 2, 1, 1.0, ap, 1, 0.0, cp, 2, 2);
        ASSERT_TRUE(compare_double_array(a0buf, expected_a0, 4, 0.0), "cblas_dsyrk_batch subset A0 unchanged");
        ASSERT_TRUE(compare_double_array(a1buf, expected_a1, 4, 0.0), "cblas_dsyrk_batch subset A1 unchanged");
        ASSERT_TRUE(compare_double_array(c0, expected_c0, 4, 1.0E-12), "cblas_dsyrk_batch subset C0");
        ASSERT_TRUE(compare_double_array(c1, expected_c1, 4, 1.0E-12), "cblas_dsyrk_batch subset C1");
    }

    TEST_CASE("special IEEE values propagate through stored triangle");
    {
        double a0[] = {(double)NAN};
        double a1[] = {(double)INFINITY};
        double c0[] = {0.0};
        double c1[] = {0.0};
        const double expected0[] = {(double)NAN};
        const double expected1[] = {(double)INFINITY};
        const double *ap[] = {a0, a1};
        double *cp[] = {c0, c1};

        cblas_dsyrk_batch('U', 'N', 1, 1, 1.0, ap, 1, 0.0, cp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(c0, expected0, 1, 0.0), "cblas_dsyrk_batch IEEE batch0");
        ASSERT_TRUE(compare_double_array_ieee(c1, expected1, 1, 0.0), "cblas_dsyrk_batch IEEE batch1");
    }

    TEST_CASE("k zero scales stored triangle without input batches");
    {
        double c0[] = {1.0, -7.0, 2.0, -3.0};
        double c1[] = {5.0, 8.0, 6.0, 7.0};
        const double expected0[] = {2.0, -7.0, 4.0, -6.0};
        const double expected1[] = {10.0, 8.0, 12.0, 14.0};
        double *cp[] = {c0, c1};

        cblas_dsyrk_batch('U', 'N', 2, 0, 1.0, NULL, 1, 2.0, cp, 2, 2);
        ASSERT_TRUE(compare_double_array(c0, expected0, 4, 1.0E-12), "cblas_dsyrk_batch k zero batch0");
        ASSERT_TRUE(compare_double_array(c1, expected1, 4, 1.0E-12), "cblas_dsyrk_batch k zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves C unchanged");
    {
        double a0[] = {3.0};
        double a1[] = {4.0};
        double c0[] = {(double)NAN};
        double c1[] = {-0.0};
        const double expected0[] = {(double)NAN};
        const double expected1[] = {-0.0};
        const double *ap[] = {a0, a1};
        double *cp[] = {c0, c1};

        cblas_dsyrk_batch('U', 'N', 1, 1, 1.0, ap, 1, 0.0, cp, 1, 0);
        ASSERT_TRUE(compare_double_array_ieee(c0, expected0, 1, 0.0), "cblas_dsyrk_batch zero batch0");
        ASSERT_TRUE(compare_double_array_ieee(c1, expected1, 1, 0.0), "cblas_dsyrk_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_dsyrk_batch_basic();
    print_test_summary("cblas_dsyrk_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
