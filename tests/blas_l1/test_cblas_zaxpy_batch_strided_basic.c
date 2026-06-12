#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zaxpy_batch_strided(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                                      long long stride_x, double _Complex *y, int incy, long long stride_y,
                                      int batch_count);

static void test_cblas_zaxpy_batch_strided_basic(void) {
    TEST_SUITE("cblas_zaxpy_batch_strided basic");

    TEST_CASE("unit stride complex updates every strided batch");
    {
        double _Complex alpha = zc(1.0, -1.0);
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(9.0, 9.0),
                               zc(0.5, -0.5), zc(2.0, 1.0), zc(8.0, 8.0)};
        double _Complex y[] = {zc(3.0, 1.0), zc(0.0, 1.0), zc(5.0, 5.0),
                               zc(-2.0, 2.0), zc(1.0, -3.0), zc(6.0, 6.0)};

        cblas_zaxpy_batch_strided(2, &alpha, x, 1, 3, y, 1, 3, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(6.0, 2.0), 1.0E-12), "cblas_zaxpy_batch_strided y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(-1.0, 2.0), 1.0E-12), "cblas_zaxpy_batch_strided y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(5.0, 5.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(-2.0, 1.0), 1.0E-12), "cblas_zaxpy_batch_strided y3");
        ASSERT_TRUE(ieee_equal_complex_double(y[4], zc(4.0, -4.0), 1.0E-12), "cblas_zaxpy_batch_strided y4");
        ASSERT_TRUE(ieee_equal_complex_double(y[5], zc(6.0, 6.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 5");
    }

    TEST_CASE("embedded subset updates respect per-batch stride windows");
    {
        double _Complex alpha = zc(1.0, 0.0);
        double _Complex x[] = {zc(1.0, 2.0), zc(9.0, 9.0), zc(-2.0, 0.5), zc(8.0, 8.0), zc(7.0, 7.0),
                               zc(4.0, -1.0), zc(7.0, 7.0), zc(-3.0, 2.0), zc(6.0, 6.0), zc(5.0, 5.0)};
        double _Complex y[] = {zc(4.0, -1.0), zc(5.0, 5.0), zc(-1.0, 2.0), zc(6.0, 6.0), zc(7.0, 7.0),
                               zc(2.0, 3.0), zc(7.0, 7.0), zc(6.0, -1.0), zc(8.0, 8.0), zc(9.0, 9.0)};

        cblas_zaxpy_batch_strided(2, &alpha, x, 2, 5, y, 2, 5, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(5.0, 1.0), 1.0E-12), "cblas_zaxpy_batch_strided subset 0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(5.0, 5.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(-3.0, 2.5), 1.0E-12), "cblas_zaxpy_batch_strided subset 2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(6.0, 6.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 3");
        ASSERT_TRUE(ieee_equal_complex_double(y[4], zc(7.0, 7.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 4");
        ASSERT_TRUE(ieee_equal_complex_double(y[5], zc(6.0, 2.0), 1.0E-12), "cblas_zaxpy_batch_strided subset 5");
        ASSERT_TRUE(ieee_equal_complex_double(y[6], zc(7.0, 7.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 6");
        ASSERT_TRUE(ieee_equal_complex_double(y[7], zc(3.0, 1.0), 1.0E-12), "cblas_zaxpy_batch_strided subset 7");
        ASSERT_TRUE(ieee_equal_complex_double(y[8], zc(8.0, 8.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 8");
        ASSERT_TRUE(ieee_equal_complex_double(y[9], zc(9.0, 9.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 9");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes");
    {
        double _Complex alpha = zc(1.0, 0.0);
        double _Complex x[] = {zc(INFINITY, 1.0), zc(NAN, -INFINITY), zc(-0.0, DBL_TRUE_MIN), zc(9.0, 9.0)};
        double _Complex y[] = {zc(1.0, 1.0), zc(2.0, 2.0), zc(3.0, -0.0), zc(7.0, 7.0)};

        cblas_zaxpy_batch_strided(3, &alpha, x, 1, 4, y, 1, 4, 1);
        ASSERT_TRUE(!isfinite(creal(y[0])) || !isfinite(cimag(y[0])), "cblas_zaxpy_batch_strided IEEE y0");
        ASSERT_TRUE(!isfinite(creal(y[1])) || !isfinite(cimag(y[1])), "cblas_zaxpy_batch_strided IEEE y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(3.0, DBL_TRUE_MIN), 0.0), "cblas_zaxpy_batch_strided IEEE y2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(7.0, 7.0), 1.0E-12), "cblas_zaxpy_batch_strided guard 3");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double _Complex alpha = zc(1.5, -0.5);
        double _Complex x[] = {zc(9.0, 0.0), zc(8.0, 1.0)};
        double _Complex y[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};
        double _Complex expected[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};

        cblas_zaxpy_batch_strided(0, &alpha, x, 1, 3, y, 1, 3, 2);
        cblas_zaxpy_batch_strided(2, &alpha, x, 1, 3, y, 1, 3, 0);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], expected[0], 0.0), "cblas_zaxpy_batch_strided quick return y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], expected[1], 0.0), "cblas_zaxpy_batch_strided quick return y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], expected[2], 0.0), "cblas_zaxpy_batch_strided quick return y2");
    }

    TEST_CASE("negative increments walk backward within each strided batch");
    {
        double _Complex alpha = zc(1.0, -1.0);
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(9.0, 9.0),
                               zc(0.5, -0.5), zc(2.0, 1.0), zc(8.0, 8.0)};
        double _Complex y[] = {zc(3.0, 1.0), zc(0.0, 1.0), zc(5.0, 5.0),
                               zc(-2.0, 2.0), zc(1.0, -3.0), zc(6.0, 6.0)};

        cblas_zaxpy_batch_strided(2, &alpha, x, -1, 3, y, -1, 3, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(6.0, 2.0), 1.0E-12), "cblas_zaxpy_batch_strided negative y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(-1.0, 2.0), 1.0E-12), "cblas_zaxpy_batch_strided negative y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(5.0, 5.0), 1.0E-12), "cblas_zaxpy_batch_strided negative guard 2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(-2.0, 1.0), 1.0E-12), "cblas_zaxpy_batch_strided negative y3");
        ASSERT_TRUE(ieee_equal_complex_double(y[4], zc(4.0, -4.0), 1.0E-12), "cblas_zaxpy_batch_strided negative y4");
        ASSERT_TRUE(ieee_equal_complex_double(y[5], zc(6.0, 6.0), 1.0E-12), "cblas_zaxpy_batch_strided negative guard 5");
    }
}

int main(void) {
    srand(42);
    test_cblas_zaxpy_batch_strided_basic();
    print_test_summary("cblas_zaxpy_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
