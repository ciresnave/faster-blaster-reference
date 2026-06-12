#include "../test_common.h"

extern void cblas_sgemv_batch_strided(char trans, int m, int n, float alpha,
                                      const float *a, int lda, long long stridea,
                                      const float *x, int incx, long long stridex,
                                      float beta, float *y, int incy, long long stridey,
                                      int batch_count);

static void test_cblas_sgemv_batch_strided_basic(void) {
    TEST_SUITE("cblas_sgemv_batch_strided basic");

    TEST_CASE("unit stride updates every batch");
    {
        const float a[] = {1.0F, 2.0F, 3.0F, 4.0F,
                           2.0F, 0.5F, -1.0F, 3.0F};
        const float x[] = {1.0F, -1.0F,
                           4.0F, 2.0F};
        float y[] = {0.0F, 0.0F,
                     0.0F, 0.0F};
        const float expected[] = {-2.0F, -2.0F,
                                  6.0F, 8.0F};

        cblas_sgemv_batch_strided('N', 2, 2, 1.0F, a, 2, 4LL, x, 1, 2LL, 0.0F, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1.0E-6F), "cblas_sgemv_batch_strided unit stride");
    }

    TEST_CASE("embedded subset updates respect explicit per-batch strides");
    {
        const float a[] = {1.0F, 2.0F, 3.0F, 4.0F, 99.0F, 98.0F,
                           2.0F, 0.0F, 1.0F, -1.0F, 97.0F, 96.0F};
        const float a_expected[] = {1.0F, 2.0F, 3.0F, 4.0F, 99.0F, 98.0F,
                                    2.0F, 0.0F, 1.0F, -1.0F, 97.0F, 96.0F};
        const float x[] = {1.0F, 11.0F, -1.0F, 22.0F,
                           2.0F, 33.0F, 3.0F, 44.0F};
        const float x_expected[] = {1.0F, 11.0F, -1.0F, 22.0F,
                                    2.0F, 33.0F, 3.0F, 44.0F};
        float y[] = {5.0F, 11.0F, 7.0F, 22.0F,
                     -4.0F, 33.0F, 1.0F, 44.0F};
        const float expected[] = {4.0F, 11.0F, 6.0F, 22.0F,
                                  -0.5F, 33.0F, -0.5F, 44.0F};

        cblas_sgemv_batch_strided('N', 2, 2, 0.5F, a, 2, 6LL, x, 2, 4LL, 1.0F, y, 2, 4LL, 2);
        ASSERT_TRUE(compare_float_array_ieee(a, a_expected, 12, 0.0F), "cblas_sgemv_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_float_array_ieee(x, x_expected, 8, 0.0F), "cblas_sgemv_batch_strided subset x unchanged");
        ASSERT_TRUE(compare_float_array(y, expected, 8, 1.0E-6F), "cblas_sgemv_batch_strided subset y");
    }

    TEST_CASE("special IEEE values propagate through explicit batch strides");
    {
        const float a[] = {1.0F, 99.0F,
                           1.0F, 98.0F};
        const float x[] = {(float)NAN, 77.0F,
                           (float)-INFINITY, 66.0F};
        float y[] = {0.0F, 55.0F,
                     0.0F, 44.0F};
        const float expected[] = {(float)NAN, 55.0F,
                                  (float)-INFINITY, 44.0F};

        cblas_sgemv_batch_strided('N', 1, 1, 1.0F, a, 1, 2LL, x, 1, 2LL, 0.0F, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 4, 0.0F), "cblas_sgemv_batch_strided IEEE propagation");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        float y[] = {5.0F, -6.0F,
                     1.5F, 2.0F};
        const float expected[] = {-10.0F, 12.0F,
                                  -3.0F, -4.0F};

        cblas_sgemv_batch_strided('N', 2, 2, 0.0F, NULL, 2, 0LL, NULL, 1, 0LL, -2.0F, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1.0E-6F), "cblas_sgemv_batch_strided alpha zero");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const float a[] = {1.0F, 2.0F, 3.0F, 4.0F,
                           2.0F, 0.5F, -1.0F, 3.0F};
        const float x[] = {1.0F, 1.0F,
                           2.0F, -2.0F};
        float y[] = {(float)NAN, -0.0F,
                     (float)INFINITY, (float)-INFINITY};
        const float expected[] = {(float)NAN, -0.0F,
                                  (float)INFINITY, (float)-INFINITY};

        cblas_sgemv_batch_strided('N', m, 2, 1.0F, a, 2, 4LL, x, 1, 2LL, 1.0F, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 4, 0.0F), "cblas_sgemv_batch_strided quick return");
    }
}

int main(void) {
    srand(42);
    test_cblas_sgemv_batch_strided_basic();
    print_test_summary("cblas_sgemv_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
