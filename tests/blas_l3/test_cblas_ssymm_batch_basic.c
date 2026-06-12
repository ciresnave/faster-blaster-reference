#include "../test_common.h"

extern void cblas_ssymm_batch(char side, char uplo, int m, int n, float alpha,
                              const float **a, int lda, const float **b, int ldb,
                              float beta, float **c, int ldc, int batch_count);

static void test_cblas_ssymm_batch_basic(void) {
    TEST_SUITE("cblas_ssymm_batch basic");

    TEST_CASE("right-side symmetric multiplies every batch");
    {
        float a0[] = {2.0F, 1.0F, 1.0F, 3.0F};
        float a1[] = {4.0F, -1.0F, -1.0F, 5.0F};
        float b0[] = {1.0F, 0.0F, 0.0F, 1.0F};
        float b1[] = {1.0F, 0.0F, 0.0F, 1.0F};
        float c0[] = {0.0F, 0.0F, 0.0F, 0.0F};
        float c1[] = {0.0F, 0.0F, 0.0F, 0.0F};
        const float expected0[] = {2.0F, 1.0F, 1.0F, 3.0F};
        const float expected1[] = {4.0F, -1.0F, -1.0F, 5.0F};
        const float *ap[] = {a0, a1};
        const float *bp[] = {b0, b1};
        float *cp[] = {c0, c1};

        cblas_ssymm_batch('R', 'U', 2, 2, 1.0F, ap, 2, bp, 2, 0.0F, cp, 2, 2);
        ASSERT_TRUE(compare_float_array(c0, expected0, 4, 1.0E-6F), "cblas_ssymm_batch right batch0");
        ASSERT_TRUE(compare_float_array(c1, expected1, 4, 1.0E-6F), "cblas_ssymm_batch right batch1");
    }

    TEST_CASE("embedded subset pointer windows keep guards unchanged");
    {
        float a0[] = {99.0F, 3.0F, 98.0F};
        float a1[] = {97.0F, 2.0F, 96.0F};
        float b0[] = {55.0F, 4.0F, 44.0F};
        float b1[] = {33.0F, 5.0F, 22.0F};
        float c0[] = {11.0F, -7.0F, 10.0F};
        float c1[] = {9.0F, -6.0F, 8.0F};
        const float expected_a0[] = {99.0F, 3.0F, 98.0F};
        const float expected_a1[] = {97.0F, 2.0F, 96.0F};
        const float expected_b0[] = {55.0F, 4.0F, 44.0F};
        const float expected_b1[] = {33.0F, 5.0F, 22.0F};
        const float expected_c0[] = {11.0F, 12.0F, 10.0F};
        const float expected_c1[] = {9.0F, 10.0F, 8.0F};
        const float *ap[] = {a0 + 1, a1 + 1};
        const float *bp[] = {b0 + 1, b1 + 1};
        float *cp[] = {c0 + 1, c1 + 1};

        cblas_ssymm_batch('L', 'U', 1, 1, 1.0F, ap, 1, bp, 1, 0.0F, cp, 1, 2);
        ASSERT_TRUE(compare_float_array(a0, expected_a0, 3, 0.0F), "cblas_ssymm_batch subset A0 unchanged");
        ASSERT_TRUE(compare_float_array(a1, expected_a1, 3, 0.0F), "cblas_ssymm_batch subset A1 unchanged");
        ASSERT_TRUE(compare_float_array(b0, expected_b0, 3, 0.0F), "cblas_ssymm_batch subset B0 unchanged");
        ASSERT_TRUE(compare_float_array(b1, expected_b1, 3, 0.0F), "cblas_ssymm_batch subset B1 unchanged");
        ASSERT_TRUE(compare_float_array(c0, expected_c0, 3, 1.0E-6F), "cblas_ssymm_batch subset C0");
        ASSERT_TRUE(compare_float_array(c1, expected_c1, 3, 1.0E-6F), "cblas_ssymm_batch subset C1");
    }

    TEST_CASE("special IEEE values propagate through every batch multiply");
    {
        float a0[] = {1.0F};
        float a1[] = {1.0F};
        float b0[] = {(float)NAN};
        float b1[] = {(float)INFINITY};
        float c0[] = {0.0F};
        float c1[] = {0.0F};
        const float expected0[] = {(float)NAN};
        const float expected1[] = {(float)INFINITY};
        const float *ap[] = {a0, a1};
        const float *bp[] = {b0, b1};
        float *cp[] = {c0, c1};

        cblas_ssymm_batch('L', 'U', 1, 1, 1.0F, ap, 1, bp, 1, 0.0F, cp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(c0, expected0, 1, 0.0F), "cblas_ssymm_batch IEEE batch0");
        ASSERT_TRUE(compare_float_array_ieee(c1, expected1, 1, 0.0F), "cblas_ssymm_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales C without input batches");
    {
        float c0[] = {3.0F};
        float c1[] = {-4.0F};
        const float expected0[] = {6.0F};
        const float expected1[] = {-8.0F};
        float *cp[] = {c0, c1};

        cblas_ssymm_batch('L', 'U', 1, 1, 0.0F, NULL, 1, NULL, 1, 2.0F, cp, 1, 2);
        ASSERT_TRUE(compare_float_array(c0, expected0, 1, 1.0E-6F), "cblas_ssymm_batch alpha zero batch0");
        ASSERT_TRUE(compare_float_array(c1, expected1, 1, 1.0E-6F), "cblas_ssymm_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves C unchanged");
    {
        float a0[] = {3.0F};
        float a1[] = {2.0F};
        float b0[] = {4.0F};
        float b1[] = {5.0F};
        float c0[] = {(float)NAN};
        float c1[] = {-0.0F};
        const float expected0[] = {(float)NAN};
        const float expected1[] = {-0.0F};
        const float *ap[] = {a0, a1};
        const float *bp[] = {b0, b1};
        float *cp[] = {c0, c1};

        cblas_ssymm_batch('L', 'U', 1, 1, 1.0F, ap, 1, bp, 1, 0.0F, cp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(c0, expected0, 1, 0.0F), "cblas_ssymm_batch zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(c1, expected1, 1, 0.0F), "cblas_ssymm_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_ssymm_batch_basic();
    print_test_summary("cblas_ssymm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
