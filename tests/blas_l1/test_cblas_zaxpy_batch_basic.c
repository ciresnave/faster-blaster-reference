#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zaxpy_batch(int n, const double _Complex *alpha, const double _Complex *x, int incx, double _Complex *y,
                              int incy, int batch_count);

static void test_cblas_zaxpy_batch_basic(void) {
    TEST_SUITE("cblas_zaxpy_batch basic");

    TEST_CASE("unit stride complex updates every batch");
    {
        double _Complex alpha = zc(1.0, -1.0);
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(0.5, -0.5), zc(2.0, 1.0)};
        double _Complex y[] = {zc(3.0, 1.0), zc(0.0, 1.0), zc(-2.0, 2.0), zc(1.0, -3.0)};

        cblas_zaxpy_batch(2, &alpha, x, 1, y, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(6.0, 2.0), 1.0E-12), "cblas_zaxpy_batch y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(-1.0, 2.0), 1.0E-12), "cblas_zaxpy_batch y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(-2.0, 1.0), 1.0E-12), "cblas_zaxpy_batch y2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(4.0, -4.0), 1.0E-12), "cblas_zaxpy_batch y3");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        double _Complex alpha = zc(1.0, 0.0);
        double _Complex x[] = {zc(1.0, 2.0), zc(9.0, 9.0), zc(-2.0, 0.5), zc(8.0, 8.0),
                               zc(4.0, -1.0), zc(7.0, 7.0), zc(-3.0, 2.0), zc(6.0, 6.0)};
        double _Complex y[] = {zc(4.0, -1.0), zc(5.0, 5.0), zc(-1.0, 2.0), zc(6.0, 6.0),
                               zc(2.0, 3.0), zc(7.0, 7.0), zc(6.0, -1.0), zc(8.0, 8.0)};

        cblas_zaxpy_batch(2, &alpha, x, 2, y, 2, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(5.0, 1.0), 1.0E-12), "cblas_zaxpy_batch subset 0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(5.0, 5.0), 1.0E-12), "cblas_zaxpy_batch guard 1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(-3.0, 2.5), 1.0E-12), "cblas_zaxpy_batch subset 2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(6.0, 6.0), 1.0E-12), "cblas_zaxpy_batch guard 3");
        ASSERT_TRUE(ieee_equal_complex_double(y[4], zc(6.0, 2.0), 1.0E-12), "cblas_zaxpy_batch subset 4");
        ASSERT_TRUE(ieee_equal_complex_double(y[5], zc(7.0, 7.0), 1.0E-12), "cblas_zaxpy_batch guard 5");
        ASSERT_TRUE(ieee_equal_complex_double(y[6], zc(3.0, 1.0), 1.0E-12), "cblas_zaxpy_batch subset 6");
        ASSERT_TRUE(ieee_equal_complex_double(y[7], zc(8.0, 8.0), 1.0E-12), "cblas_zaxpy_batch guard 7");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes");
    {
        double _Complex alpha = zc(1.0, 0.0);
        double _Complex x[] = {zc(INFINITY, 1.0), zc(NAN, -INFINITY), zc(-0.0, DBL_TRUE_MIN)};
        double _Complex y[] = {zc(1.0, 1.0), zc(2.0, 2.0), zc(3.0, -0.0)};

        cblas_zaxpy_batch(3, &alpha, x, 1, y, 1, 1);
        ASSERT_TRUE(!isfinite(creal(y[0])) || !isfinite(cimag(y[0])), "cblas_zaxpy_batch IEEE y0");
        ASSERT_TRUE(!isfinite(creal(y[1])) || !isfinite(cimag(y[1])), "cblas_zaxpy_batch IEEE y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(3.0, DBL_TRUE_MIN), 0.0), "cblas_zaxpy_batch IEEE y2");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double _Complex alpha = zc(1.5, -0.5);
        double _Complex x[] = {zc(9.0, 0.0), zc(8.0, 1.0)};
        double _Complex y[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};
        double _Complex expected[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};

        cblas_zaxpy_batch(0, &alpha, x, 1, y, 1, 2);
        cblas_zaxpy_batch(2, &alpha, x, 1, y, 1, 0);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], expected[0], 0.0), "cblas_zaxpy_batch quick return y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], expected[1], 0.0), "cblas_zaxpy_batch quick return y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], expected[2], 0.0), "cblas_zaxpy_batch quick return y2");
    }

    TEST_CASE("negative increments walk backward within each batch");
    {
        double _Complex alpha = zc(1.0, -1.0);
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(0.5, -0.5), zc(2.0, 1.0)};
        double _Complex y[] = {zc(3.0, 1.0), zc(0.0, 1.0), zc(-2.0, 2.0), zc(1.0, -3.0)};

        cblas_zaxpy_batch(2, &alpha, x, -1, y, -1, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(6.0, 2.0), 1.0E-12), "cblas_zaxpy_batch negative y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(-1.0, 2.0), 1.0E-12), "cblas_zaxpy_batch negative y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(-2.0, 1.0), 1.0E-12), "cblas_zaxpy_batch negative y2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(4.0, -4.0), 1.0E-12), "cblas_zaxpy_batch negative y3");
    }
}

int main(void) {
    srand(42);
    test_cblas_zaxpy_batch_basic();
    print_test_summary("cblas_zaxpy_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
