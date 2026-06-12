#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_cgemv_batch_strided(char trans, int m, int n, float _Complex alpha,
                                      const float _Complex *a, int lda, long long stridea,
                                      const float _Complex *x, int incx, long long stridex,
                                      float _Complex beta, float _Complex *y, int incy,
                                      long long stridey, int batch_count);

static void test_cblas_cgemv_batch_strided_basic(void) {
    TEST_SUITE("cblas_cgemv_batch_strided basic");

    TEST_CASE("unit stride complex updates every batch");
    {
        const float _Complex a[] = {fc(1.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, 0.0F),
                                    fc(2.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(-1.0F, 0.0F)};
        const float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.5F),
                                    fc(0.5F, -0.5F), fc(2.0F, 1.0F)};
        float _Complex y[] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F),
                              fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
        const float _Complex expected[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.5F),
                                           fc(1.0F, -1.0F), fc(-2.0F, -1.0F)};

        cblas_cgemv_batch_strided('N', 2, 2, fc(1.0F, 0.0F), a, 2, 4LL, x, 1, 2LL, fc(0.0F, 0.0F), y, 1, 2LL, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 4, 1.0E-6F), "cblas_cgemv_batch_strided unit stride");
    }

    TEST_CASE("embedded subset updates respect explicit per-batch strides");
    {
        const float _Complex a[] = {fc(1.0F, 1.0F),  fc(3.0F, 0.0F),  fc(2.0F, -1.0F), fc(4.0F, 2.0F),
                                    fc(90.0F, 0.0F), fc(91.0F, 0.0F), fc(2.0F, 0.0F),  fc(-1.0F, 1.0F),
                                    fc(0.5F, 2.0F),  fc(3.0F, -1.0F), fc(92.0F, 0.0F), fc(93.0F, 0.0F)};
        const float _Complex a_expected[] = {fc(1.0F, 1.0F),  fc(3.0F, 0.0F),  fc(2.0F, -1.0F), fc(4.0F, 2.0F),
                                             fc(90.0F, 0.0F), fc(91.0F, 0.0F), fc(2.0F, 0.0F),  fc(-1.0F, 1.0F),
                                             fc(0.5F, 2.0F),  fc(3.0F, -1.0F), fc(92.0F, 0.0F), fc(93.0F, 0.0F)};
        const float _Complex x[] = {fc(1.0F, -1.0F), fc(2.0F, 0.0F),  fc(80.0F, 0.0F),
                                    fc(1.0F, 2.0F),  fc(-0.5F, 0.0F), fc(81.0F, 0.0F)};
        const float _Complex x_expected[] = {fc(1.0F, -1.0F), fc(2.0F, 0.0F),  fc(80.0F, 0.0F),
                                             fc(1.0F, 2.0F),  fc(-0.5F, 0.0F), fc(81.0F, 0.0F)};
        float _Complex y[] = {fc(0.5F, 0.25F), fc(-1.0F, 0.5F), fc(70.0F, 0.0F),
                              fc(1.0F, -1.0F), fc(-2.0F, 0.5F), fc(71.0F, 0.0F)};
        const float _Complex expected[] = {fc(6.0F, -2.0F), fc(11.0F, 1.0F),  fc(70.0F, 0.0F),
                                           fc(1.75F, 3.0F), fc(-4.5F, -0.5F), fc(71.0F, 0.0F)};

        cblas_cgemv_batch_strided('N', 2, 2, fc(1.0F, 0.0F), a, 2, 6LL, x, 1, 3LL, fc(0.0F, 0.0F), y, 1, 3LL, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a, a_expected, 12, 0.0F), "cblas_cgemv_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(x, x_expected, 6, 0.0F), "cblas_cgemv_batch_strided subset x unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 6, 1.0E-6F), "cblas_cgemv_batch_strided subset y");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes across explicit strides");
    {
        const float _Complex a[] = {fc(1.0F, 0.0F), fc(55.0F, 0.0F),
                                    fc(1.0F, 0.0F), fc(44.0F, 0.0F)};
        const float _Complex x[] = {fc((float)INFINITY, 1.0F), fc(9.0F, 9.0F),
                                    fc((float)NAN, (float)-INFINITY), fc(8.0F, 8.0F)};
        float _Complex y[] = {fc(0.0F, 0.0F), fc(7.0F, 7.0F),
                              fc(0.0F, 0.0F), fc(6.0F, 6.0F)};

        cblas_cgemv_batch_strided('N', 1, 1, fc(1.0F, 0.0F), a, 1, 2LL, x, 1, 2LL, fc(0.0F, 0.0F), y, 1, 2LL, 2);
        ASSERT_TRUE(!isfinite(crealf(y[0])) || !isfinite(cimagf(y[0])), "cblas_cgemv_batch_strided IEEE batch0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(7.0F, 7.0F), 0.0F), "cblas_cgemv_batch_strided IEEE guard0");
        ASSERT_TRUE(!isfinite(crealf(y[2])) || !isfinite(cimagf(y[2])), "cblas_cgemv_batch_strided IEEE batch1");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(6.0F, 6.0F), 0.0F), "cblas_cgemv_batch_strided IEEE guard1");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        float _Complex y[] = {fc(5.0F, -1.0F), fc(-6.0F, 2.0F),
                              fc(1.5F, 0.5F), fc(2.0F, -0.25F)};
        const float _Complex expected[] = {fc(-10.0F, 2.0F), fc(12.0F, -4.0F),
                                           fc(-3.0F, -1.0F), fc(-4.0F, 0.5F)};

        cblas_cgemv_batch_strided('N', 2, 2, fc(0.0F, 0.0F), NULL, 2, 0LL, NULL, 1, 0LL, fc(-2.0F, 0.0F), y, 1, 2LL, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 4, 1.0E-6F), "cblas_cgemv_batch_strided alpha zero");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const float _Complex a[] = {fc(1.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, 0.0F),
                                    fc(2.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(-1.0F, 0.0F)};
        const float _Complex x[] = {fc(1.0F, 0.0F), fc(-1.0F, 1.0F),
                                    fc(2.0F, 0.0F), fc(3.0F, 4.0F)};
        float _Complex y[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F),
                              fc((float)INFINITY, (float)-INFINITY), fc(3.0F, 4.0F)};
        const float _Complex expected[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F),
                                           fc((float)INFINITY, (float)-INFINITY), fc(3.0F, 4.0F)};

        cblas_cgemv_batch_strided('N', m, 2, fc(1.0F, 0.0F), a, 2, 4LL, x, 1, 2LL, fc(1.0F, 0.0F), y, 1, 2LL, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], expected[0], 0.0F), "cblas_cgemv_batch_strided quick return batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], expected[1], 0.0F), "cblas_cgemv_batch_strided quick return batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], expected[2], 0.0F), "cblas_cgemv_batch_strided quick return batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], expected[3], 0.0F), "cblas_cgemv_batch_strided quick return batch1 y1");
    }
}

int main(void) {
    srand(42);
    test_cblas_cgemv_batch_strided_basic();
    print_test_summary("cblas_cgemv_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
