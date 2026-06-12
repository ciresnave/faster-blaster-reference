#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zgemv_batch_strided(char trans, int m, int n, double _Complex alpha,
                                      const double _Complex *a, int lda, long long stridea,
                                      const double _Complex *x, int incx, long long stridex,
                                      double _Complex beta, double _Complex *y, int incy,
                                      long long stridey, int batch_count);

static void test_cblas_zgemv_batch_strided_basic(void) {
    TEST_SUITE("cblas_zgemv_batch_strided basic");

    TEST_CASE("unit stride complex updates every batch");
    {
        const double _Complex a[] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0),
                                     zc(2.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(-1.0, 0.0)};
        const double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.5),
                                     zc(0.5, -0.5), zc(2.0, 1.0)};
        double _Complex y[] = {zc(0.0, 0.0), zc(0.0, 0.0),
                               zc(0.0, 0.0), zc(0.0, 0.0)};
        const double _Complex expected[] = {zc(1.0, 2.0), zc(-1.0, 0.5),
                                            zc(1.0, -1.0), zc(-2.0, -1.0)};

        cblas_zgemv_batch_strided('N', 2, 2, zc(1.0, 0.0), a, 2, 4LL, x, 1, 2LL, zc(0.0, 0.0), y, 1, 2LL, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 4, 1.0E-12), "cblas_zgemv_batch_strided unit stride");
    }

    TEST_CASE("embedded subset updates respect explicit per-batch strides");
    {
        const double _Complex a[] = {zc(1.0, 1.0),  zc(3.0, 0.0),  zc(2.0, -1.0), zc(4.0, 2.0),
                                     zc(90.0, 0.0), zc(91.0, 0.0), zc(2.0, 0.0),  zc(-1.0, 1.0),
                                     zc(0.5, 2.0),  zc(3.0, -1.0), zc(92.0, 0.0), zc(93.0, 0.0)};
        const double _Complex a_expected[] = {zc(1.0, 1.0),  zc(3.0, 0.0),  zc(2.0, -1.0), zc(4.0, 2.0),
                                              zc(90.0, 0.0), zc(91.0, 0.0), zc(2.0, 0.0),  zc(-1.0, 1.0),
                                              zc(0.5, 2.0),  zc(3.0, -1.0), zc(92.0, 0.0), zc(93.0, 0.0)};
        const double _Complex x[] = {zc(1.0, -1.0), zc(2.0, 0.0),  zc(80.0, 0.0),
                                     zc(1.0, 2.0),  zc(-0.5, 0.0), zc(81.0, 0.0)};
        const double _Complex x_expected[] = {zc(1.0, -1.0), zc(2.0, 0.0),  zc(80.0, 0.0),
                                              zc(1.0, 2.0),  zc(-0.5, 0.0), zc(81.0, 0.0)};
        double _Complex y[] = {zc(0.5, 0.25), zc(-1.0, 0.5), zc(70.0, 0.0),
                               zc(1.0, -1.0), zc(-2.0, 0.5), zc(71.0, 0.0)};
        const double _Complex expected[] = {zc(6.0, -2.0), zc(11.0, 1.0),  zc(70.0, 0.0),
                                            zc(1.75, 3.0), zc(-4.5, -0.5), zc(71.0, 0.0)};

        cblas_zgemv_batch_strided('N', 2, 2, zc(1.0, 0.0), a, 2, 6LL, x, 1, 3LL, zc(0.0, 0.0), y, 1, 3LL, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a, a_expected, 12, 0.0), "cblas_zgemv_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(x, x_expected, 6, 0.0), "cblas_zgemv_batch_strided subset x unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 6, 1.0E-12), "cblas_zgemv_batch_strided subset y");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes across explicit strides");
    {
        const double _Complex a[] = {zc(1.0, 0.0), zc(55.0, 0.0),
                                     zc(1.0, 0.0), zc(44.0, 0.0)};
        const double _Complex x[] = {zc((double)INFINITY, 1.0), zc(9.0, 9.0),
                                     zc((double)NAN, (double)-INFINITY), zc(8.0, 8.0)};
        double _Complex y[] = {zc(0.0, 0.0), zc(7.0, 7.0),
                               zc(0.0, 0.0), zc(6.0, 6.0)};

        cblas_zgemv_batch_strided('N', 1, 1, zc(1.0, 0.0), a, 1, 2LL, x, 1, 2LL, zc(0.0, 0.0), y, 1, 2LL, 2);
        ASSERT_TRUE(!isfinite(creal(y[0])) || !isfinite(cimag(y[0])), "cblas_zgemv_batch_strided IEEE batch0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(7.0, 7.0), 0.0), "cblas_zgemv_batch_strided IEEE guard0");
        ASSERT_TRUE(!isfinite(creal(y[2])) || !isfinite(cimag(y[2])), "cblas_zgemv_batch_strided IEEE batch1");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(6.0, 6.0), 0.0), "cblas_zgemv_batch_strided IEEE guard1");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        double _Complex y[] = {zc(5.0, -1.0), zc(-6.0, 2.0),
                               zc(1.5, 0.5), zc(2.0, -0.25)};
        const double _Complex expected[] = {zc(-10.0, 2.0), zc(12.0, -4.0),
                                            zc(-3.0, -1.0), zc(-4.0, 0.5)};

        cblas_zgemv_batch_strided('N', 2, 2, zc(0.0, 0.0), NULL, 2, 0LL, NULL, 1, 0LL, zc(-2.0, 0.0), y, 1, 2LL, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 4, 1.0E-12), "cblas_zgemv_batch_strided alpha zero");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const double _Complex a[] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0),
                                     zc(2.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(-1.0, 0.0)};
        const double _Complex x[] = {zc(1.0, 0.0), zc(-1.0, 1.0),
                                     zc(2.0, 0.0), zc(3.0, 4.0)};
        double _Complex y[] = {zc((double)NAN, 1.0), zc(-0.0, 2.0),
                               zc((double)INFINITY, (double)-INFINITY), zc(3.0, 4.0)};
        const double _Complex expected[] = {zc((double)NAN, 1.0), zc(-0.0, 2.0),
                                            zc((double)INFINITY, (double)-INFINITY), zc(3.0, 4.0)};

        cblas_zgemv_batch_strided('N', m, 2, zc(1.0, 0.0), a, 2, 4LL, x, 1, 2LL, zc(1.0, 0.0), y, 1, 2LL, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], expected[0], 0.0), "cblas_zgemv_batch_strided quick return batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], expected[1], 0.0), "cblas_zgemv_batch_strided quick return batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], expected[2], 0.0), "cblas_zgemv_batch_strided quick return batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], expected[3], 0.0), "cblas_zgemv_batch_strided quick return batch1 y1");
    }
}

int main(void) {
    srand(42);
    test_cblas_zgemv_batch_strided_basic();
    print_test_summary("cblas_zgemv_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
