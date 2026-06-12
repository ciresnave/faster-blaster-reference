#include "../test_common.h"

extern void cblas_ssyr2k_batch(char uplo, char trans, int n, int k, float alpha,
                               const float **a, int lda, const float **b, int ldb,
                               float beta, float **c, int ldc, int batch_count);

static void test_cblas_ssyr2k_batch_basic(void) {
    TEST_SUITE("cblas_ssyr2k_batch basic");

    TEST_CASE("upper triangle updates every batch and preserves lower guards");
    {
        float a0[] = {1.0F, 2.0F};
        float b0[] = {3.0F, 4.0F};
        float a1[] = {2.0F, 1.0F};
        float b1[] = {5.0F, 3.0F};
        float c0[] = {0.0F, -7.0F, 0.0F, 0.0F};
        float c1[] = {0.0F, -8.0F, 0.0F, 0.0F};
        const float expected0[] = {6.0F, -7.0F, 10.0F, 16.0F};
        const float expected1[] = {20.0F, -8.0F, 11.0F, 6.0F};
        const float *ap[] = {a0, a1};
        const float *bp[] = {b0, b1};
        float *cp[] = {c0, c1};

        cblas_ssyr2k_batch('U', 'N', 2, 1, 1.0F, ap, 2, bp, 2, 0.0F, cp, 2, 2);
        ASSERT_TRUE(compare_float_array(c0, expected0, 4, 1.0E-6F), "cblas_ssyr2k_batch upper batch0");
        ASSERT_TRUE(compare_float_array(c1, expected1, 4, 1.0E-6F), "cblas_ssyr2k_batch upper batch1");
    }

    TEST_CASE("transposed lower updates from pointer windows keep guards unchanged");
    {
        float a0buf[] = {99.0F, 2.0F, 3.0F, 98.0F};
        float b0buf[] = {55.0F, 4.0F, 5.0F, 44.0F};
        float a1buf[] = {97.0F, 1.0F, 4.0F, 96.0F};
        float b1buf[] = {33.0F, 2.0F, 6.0F, 22.0F};
        float c0[] = {1.0F, 2.0F, 77.0F, 4.0F};
        float c1[] = {5.0F, 6.0F, 66.0F, 7.0F};
        const float expected_a0[] = {99.0F, 2.0F, 3.0F, 98.0F};
        const float expected_b0[] = {55.0F, 4.0F, 5.0F, 44.0F};
        const float expected_a1[] = {97.0F, 1.0F, 4.0F, 96.0F};
        const float expected_b1[] = {33.0F, 2.0F, 6.0F, 22.0F};
        const float expected_c0[] = {16.0F, 22.0F, 77.0F, 30.0F};
        const float expected_c1[] = {4.0F, 14.0F, 66.0F, 48.0F};
        const float *ap[] = {a0buf + 1, a1buf + 1};
        const float *bp[] = {b0buf + 1, b1buf + 1};
        float *cp[] = {c0, c1};

        cblas_ssyr2k_batch('L', 'T', 2, 1, 1.0F, ap, 1, bp, 1, 0.0F, cp, 2, 2);
        ASSERT_TRUE(compare_float_array(a0buf, expected_a0, 4, 0.0F), "cblas_ssyr2k_batch subset A0 unchanged");
        ASSERT_TRUE(compare_float_array(b0buf, expected_b0, 4, 0.0F), "cblas_ssyr2k_batch subset B0 unchanged");
        ASSERT_TRUE(compare_float_array(a1buf, expected_a1, 4, 0.0F), "cblas_ssyr2k_batch subset A1 unchanged");
        ASSERT_TRUE(compare_float_array(b1buf, expected_b1, 4, 0.0F), "cblas_ssyr2k_batch subset B1 unchanged");
        ASSERT_TRUE(compare_float_array(c0, expected_c0, 4, 1.0E-6F), "cblas_ssyr2k_batch subset C0");
        ASSERT_TRUE(compare_float_array(c1, expected_c1, 4, 1.0E-6F), "cblas_ssyr2k_batch subset C1");
    }

    TEST_CASE("special IEEE values propagate through stored triangle");
    {
        float a0[] = {(float)NAN};
        float b0[] = {1.0F};
        float a1[] = {(float)INFINITY};
        float b1[] = {2.0F};
        float c0[] = {0.0F};
        float c1[] = {0.0F};
        const float expected0[] = {(float)NAN};
        const float expected1[] = {(float)INFINITY};
        const float *ap[] = {a0, a1};
        const float *bp[] = {b0, b1};
        float *cp[] = {c0, c1};

        cblas_ssyr2k_batch('U', 'N', 1, 1, 1.0F, ap, 1, bp, 1, 0.0F, cp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(c0, expected0, 1, 0.0F), "cblas_ssyr2k_batch IEEE batch0");
        ASSERT_TRUE(compare_float_array_ieee(c1, expected1, 1, 0.0F), "cblas_ssyr2k_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales stored triangle without input batches");
    {
        float c0[] = {1.0F, -7.0F, 2.0F, -3.0F};
        float c1[] = {5.0F, 8.0F, 6.0F, 7.0F};
        const float expected0[] = {2.0F, -7.0F, 4.0F, -6.0F};
        const float expected1[] = {10.0F, 8.0F, 12.0F, 14.0F};
        float *cp[] = {c0, c1};

        cblas_ssyr2k_batch('U', 'N', 2, 1, 0.0F, NULL, 1, NULL, 1, 2.0F, cp, 2, 2);
        ASSERT_TRUE(compare_float_array(c0, expected0, 4, 1.0E-6F), "cblas_ssyr2k_batch alpha zero batch0");
        ASSERT_TRUE(compare_float_array(c1, expected1, 4, 1.0E-6F), "cblas_ssyr2k_batch alpha zero batch1");
    }

    TEST_CASE("batch_count zero quick return leaves C unchanged");
    {
        float a0[] = {3.0F};
        float b0[] = {2.0F};
        float a1[] = {4.0F};
        float b1[] = {1.0F};
        float c0[] = {(float)NAN};
        float c1[] = {-0.0F};
        const float expected0[] = {(float)NAN};
        const float expected1[] = {-0.0F};
        const float *ap[] = {a0, a1};
        const float *bp[] = {b0, b1};
        float *cp[] = {c0, c1};

        cblas_ssyr2k_batch('U', 'N', 1, 1, 1.0F, ap, 1, bp, 1, 0.0F, cp, 1, 0);
        ASSERT_TRUE(compare_float_array_ieee(c0, expected0, 1, 0.0F), "cblas_ssyr2k_batch zero batch0");
        ASSERT_TRUE(compare_float_array_ieee(c1, expected1, 1, 0.0F), "cblas_ssyr2k_batch zero batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_ssyr2k_batch_basic();
    print_test_summary("cblas_ssyr2k_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
