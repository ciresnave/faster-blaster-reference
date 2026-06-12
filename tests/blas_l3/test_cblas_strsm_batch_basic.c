#include "../test_common.h"

extern void cblas_strsm_batch(char side, char uplo, char trans, char diag, int m, int n,
                              float alpha, const float **a, int lda, float **b, int ldb,
                              int batch_count);

static void test_cblas_strsm_batch_basic(void) {
    TEST_SUITE("cblas_strsm_batch basic");

    TEST_CASE("unit systems solve every batch");
    {
        float a0[] = {2.0F};
        float a1[] = {4.0F};
        float b0[] = {8.0F};
        float b1[] = {12.0F};
        const float expected0[] = {4.0F};
        const float expected1[] = {3.0F};
        const float *ap[] = {a0, a1};
        float *bp[] = {b0, b1};

        cblas_strsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0F, ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_float_array(b0, expected0, 1, 1.0E-6F), "cblas_strsm_batch unit batch0");
        ASSERT_TRUE(compare_float_array(b1, expected1, 1, 1.0E-6F), "cblas_strsm_batch unit batch1");
    }

    TEST_CASE("embedded subset pointer windows keep guards unchanged");
    {
        float a0[] = {99.0F, 2.0F, 98.0F};
        float a1[] = {97.0F, 4.0F, 96.0F};
        float b0[] = {55.0F, 8.0F, 44.0F};
        float b1[] = {33.0F, 12.0F, 22.0F};
        const float expected_a0[] = {99.0F, 2.0F, 98.0F};
        const float expected_a1[] = {97.0F, 4.0F, 96.0F};
        const float expected_b0[] = {55.0F, 4.0F, 44.0F};
        const float expected_b1[] = {33.0F, 3.0F, 22.0F};
        const float *ap[] = {a0 + 1, a1 + 1};
        float *bp[] = {b0 + 1, b1 + 1};

        cblas_strsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0F, ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_float_array(a0, expected_a0, 3, 0.0F), "cblas_strsm_batch subset A0 unchanged");
        ASSERT_TRUE(compare_float_array(a1, expected_a1, 3, 0.0F), "cblas_strsm_batch subset A1 unchanged");
        ASSERT_TRUE(compare_float_array(b0, expected_b0, 3, 1.0E-6F), "cblas_strsm_batch subset B0");
        ASSERT_TRUE(compare_float_array(b1, expected_b1, 3, 1.0E-6F), "cblas_strsm_batch subset B1");
    }

    TEST_CASE("special IEEE values propagate through the batch solve");
    {
        float a0[] = {1.0F};
        float a1[] = {1.0F};
        float b0[] = {(float)NAN};
        float b1[] = {(float)INFINITY};
        const float expected0[] = {(float)NAN};
        const float expected1[] = {(float)INFINITY};
        const float *ap[] = {a0, a1};
        float *bp[] = {b0, b1};

        cblas_strsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0F, ap, 1, bp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(b0, expected0, 1, 0.0F), "cblas_strsm_batch IEEE batch0");
        ASSERT_TRUE(compare_float_array_ieee(b1, expected1, 1, 0.0F), "cblas_strsm_batch IEEE batch1");
    }

    TEST_CASE("alpha zero zeros RHS without requiring NULL A");
    {
        float b0[] = {(float)NAN};
        float b1[] = {(float)-INFINITY};
        const float expected0[] = {0.0F};
        const float expected1[] = {0.0F};
        float *bp[] = {b0, b1};

        cblas_strsm_batch('L', 'U', 'N', 'N', 1, 1, 0.0F, NULL, 1, bp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(b0, expected0, 1, 0.0F), "cblas_strsm_batch alpha zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(b1, expected1, 1, 0.0F), "cblas_strsm_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves RHS unchanged");
    {
        float a0[] = {2.0F};
        float a1[] = {4.0F};
        float b0[] = {(float)NAN};
        float b1[] = {-0.0F};
        const float expected0[] = {(float)NAN};
        const float expected1[] = {-0.0F};
        const float *ap[] = {a0, a1};
        float *bp[] = {b0, b1};

        cblas_strsm_batch('L', 'U', 'N', 'N', 1, 1, 1.0F, ap, 1, bp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(b0, expected0, 1, 0.0F), "cblas_strsm_batch zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(b1, expected1, 1, 0.0F), "cblas_strsm_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_strsm_batch_basic();
    print_test_summary("cblas_strsm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
