#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void zaxpby(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex beta,
                   double _Complex *y, int incy);
extern void cblas_zaxpby(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                         const double _Complex *beta, double _Complex *y, int incy);

static void test_zaxpby_basic(void) {
    TEST_SUITE("zaxpby basic");

    TEST_CASE("unit stride complex blend");
    {
        double _Complex alpha = zc(1.0, -1.0);
        double _Complex beta = zc(0.5, 0.25);
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(0.5, -0.5)};
        double _Complex y[] = {zc(3.0, 1.0), zc(0.0, 1.0), zc(-2.0, 2.0)};

        zaxpby(3, alpha, x, 1, beta, y, 1);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(4.25, 2.25), 1.0E-12), "zaxpby y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(-1.25, 1.5), 1.0E-12), "zaxpby y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(-1.5, -0.5), 1.0E-12), "zaxpby y2");
    }

    TEST_CASE("cblas alias updates only embedded subset");
    {
        double _Complex alpha = zc(1.0, 0.0);
        double _Complex beta = zc(0.0, 0.0);
        double _Complex x[] = {zc(9.0, 9.0), zc(1.0, 2.0), zc(8.0, 8.0), zc(-2.0, 0.5), zc(7.0, 7.0)};
        double _Complex y[] = {zc(6.0, 6.0), zc(4.0, -1.0), zc(5.0, 5.0), zc(-1.0, 2.0), zc(4.0, 4.0)};

        cblas_zaxpby(2, &alpha, &x[1], 2, &beta, &y[1], 2);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(6.0, 6.0), 1.0E-12), "cblas_zaxpby guard 0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(1.0, 2.0), 1.0E-12), "cblas_zaxpby subset 1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(5.0, 5.0), 1.0E-12), "cblas_zaxpby guard 2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], zc(-2.0, 0.5), 1.0E-12), "cblas_zaxpby subset 3");
        ASSERT_TRUE(ieee_equal_complex_double(y[4], zc(4.0, 4.0), 1.0E-12), "cblas_zaxpby guard 4");
    }

    TEST_CASE("special IEEE values propagate when beta is zero");
    {
        double _Complex alpha = zc(0.0, 0.0);
        double _Complex beta = zc(1.0, 0.0);
        double _Complex x[] = {zc(3.0, 1.0), zc(0.0, 1.0), zc(-2.0, 2.0)};
        double _Complex y[] = {zc(INFINITY, 1.0), zc(INFINITY, -INFINITY), zc(-0.0, DBL_TRUE_MIN)};
        double _Complex expected[] = {zc(INFINITY, 1.0), zc(INFINITY, -INFINITY), zc(-0.0, DBL_TRUE_MIN)};

        zaxpby(3, alpha, x, 1, beta, y, 1);
        ASSERT_TRUE(!isfinite(creal(y[0])) || !isfinite(cimag(y[0])), "zaxpby IEEE y0");
        ASSERT_TRUE(!isfinite(creal(y[1])) || !isfinite(cimag(y[1])), "zaxpby IEEE y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], expected[2], 0.0), "zaxpby IEEE y2");
    }

    TEST_CASE("zero length quick return leaves y unchanged");
    {
        double _Complex alpha = zc(1.5, -0.5);
        double _Complex beta = zc(-2.0, 0.25);
        double _Complex x[] = {zc(9.0, 0.0)};
        double _Complex y[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};
        double _Complex expected[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};

        cblas_zaxpby(0, &alpha, x, 1, &beta, y, 1);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], expected[0], 0.0), "cblas_zaxpby quick return y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], expected[1], 0.0), "cblas_zaxpby quick return y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], expected[2], 0.0), "cblas_zaxpby quick return y2");
    }

    TEST_CASE("negative increments walk backward");
    {
        double _Complex alpha = zc(1.0, -1.0);
        double _Complex beta = zc(0.5, 0.25);
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(0.5, -0.5)};
        double _Complex y[] = {zc(3.0, 1.0), zc(0.0, 1.0), zc(-2.0, 2.0)};

        zaxpby(3, alpha, x, -1, beta, y, -1);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], zc(4.25, 2.25), 1.0E-12), "zaxpby negative y0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], zc(-1.25, 1.5), 1.0E-12), "zaxpby negative y1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], zc(-1.5, -0.5), 1.0E-12), "zaxpby negative y2");
    }
}

int main(void) {
    srand(42);
    test_zaxpby_basic();
    print_test_summary("zaxpby");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}