#include "../test_common.h"

extern void cblas_sgemv_batch(char trans, int m, int n, float alpha,
                              const float **a, int lda, const float **x, int incx,
                              float beta, float **y, int incy, int batch_count);

static void test_cblas_sgemv_batch_basic(void) {
    TEST_SUITE("cblas_sgemv_batch basic");

    TEST_CASE("unit stride updates every batch");
    {
        const float a0[] = {1.0F, 2.0F, 3.0F, 4.0F};
        const float a1[] = {2.0F, 0.5F, -1.0F, 3.0F};
        const float x0[] = {1.0F, -1.0F};
        const float x1[] = {4.0F, 2.0F};
        float y0[] = {0.0F, 0.0F};
        float y1[] = {0.0F, 0.0F};
        const float expected0[] = {-2.0F, -2.0F};
        const float expected1[] = {6.0F, 8.0F};
        const float *ap[] = {a0, a1};
        const float *xp[] = {x0, x1};
        float *yp[] = {y0, y1};

        cblas_sgemv_batch('N', 2, 2, 1.0F, ap, 2, xp, 1, 0.0F, yp, 1, 2);
        ASSERT_TRUE(compare_float_array(y0, expected0, 2, 1.0E-6F), "cblas_sgemv_batch unit stride batch0");
        ASSERT_TRUE(compare_float_array(y1, expected1, 2, 1.0E-6F), "cblas_sgemv_batch unit stride batch1");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        const float a0[] = {1.0F, 2.0F, 3.0F, 4.0F};
        const float a1[] = {2.0F, 0.0F, 1.0F, -1.0F};
        const float x0[] = {1.0F, 99.0F, -1.0F, 88.0F};
        const float x1[] = {2.0F, 77.0F, 3.0F, 66.0F};
        float y0[] = {5.0F, 11.0F, 7.0F, 22.0F};
        float y1[] = {-4.0F, 33.0F, 1.0F, 44.0F};
        const float expected0[] = {4.0F, 11.0F, 6.0F, 22.0F};
        const float expected1[] = {-0.5F, 33.0F, -0.5F, 44.0F};
        const float *ap[] = {a0, a1};
        const float *xp[] = {x0, x1};
        float *yp[] = {y0, y1};

        cblas_sgemv_batch('N', 2, 2, 0.5F, ap, 2, xp, 2, 1.0F, yp, 2, 2);
        ASSERT_TRUE(compare_float_array(y0, expected0, 4, 1.0E-6F), "cblas_sgemv_batch subset batch0");
        ASSERT_TRUE(compare_float_array(y1, expected1, 4, 1.0E-6F), "cblas_sgemv_batch subset batch1");
    }

    TEST_CASE("special IEEE values propagate through the batch kernel");
    {
        const float a0[] = {1.0F};
        const float a1[] = {1.0F};
        const float x0[] = {(float)NAN};
        const float x1[] = {(float)-INFINITY};
        float y0[] = {0.0F};
        float y1[] = {0.0F};
        const float expected0[] = {(float)NAN};
        const float expected1[] = {(float)-INFINITY};
        const float *ap[] = {a0, a1};
        const float *xp[] = {x0, x1};
        float *yp[] = {y0, y1};

        cblas_sgemv_batch('N', 1, 1, 1.0F, ap, 1, xp, 1, 0.0F, yp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(y0, expected0, 1, 0.0F), "cblas_sgemv_batch IEEE batch0");
        ASSERT_TRUE(compare_float_array_ieee(y1, expected1, 1, 0.0F), "cblas_sgemv_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        float y0[] = {5.0F, -6.0F};
        float y1[] = {1.5F, 2.0F};
        const float expected0[] = {-10.0F, 12.0F};
        const float expected1[] = {-3.0F, -4.0F};
        float *yp[] = {y0, y1};

        cblas_sgemv_batch('N', 2, 2, 0.0F, NULL, 2, NULL, 1, -2.0F, yp, 1, 2);
        ASSERT_TRUE(compare_float_array(y0, expected0, 2, 1.0E-6F), "cblas_sgemv_batch alpha zero batch0");
        ASSERT_TRUE(compare_float_array(y1, expected1, 2, 1.0E-6F), "cblas_sgemv_batch alpha zero batch1");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const float a0[] = {1.0F, 2.0F, 3.0F, 4.0F};
        const float a1[] = {2.0F, 0.5F, -1.0F, 3.0F};
        const float x0[] = {1.0F, 1.0F};
        const float x1[] = {2.0F, -2.0F};
        float y0[] = {(float)NAN, -0.0F};
        float y1[] = {(float)INFINITY, (float)-INFINITY};
        const float expected0[] = {(float)NAN, -0.0F};
        const float expected1[] = {(float)INFINITY, (float)-INFINITY};
        const float *ap[] = {a0, a1};
        const float *xp[] = {x0, x1};
        float *yp[] = {y0, y1};

        cblas_sgemv_batch('N', m, 2, 1.0F, ap, 2, xp, 1, 1.0F, yp, 1, 2);
        ASSERT_TRUE(compare_float_array_ieee(y0, expected0, 2, 0.0F), "cblas_sgemv_batch quick return batch0");
        ASSERT_TRUE(compare_float_array_ieee(y1, expected1, 2, 0.0F), "cblas_sgemv_batch quick return batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_sgemv_batch_basic();
    print_test_summary("cblas_sgemv_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
