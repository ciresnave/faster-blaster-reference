#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void caxpby(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex beta, float _Complex *y,
                   int incy);
extern void cblas_caxpby(int n, const float _Complex *alpha, const float _Complex *x, int incx, const float _Complex *beta,
                         float _Complex *y, int incy);

static void test_caxpby_basic(void) {
    TEST_SUITE("caxpby basic");

    TEST_CASE("unit stride complex blend");
    {
        float _Complex alpha = fc(1.0F, -1.0F);
        float _Complex beta = fc(0.5F, 0.25F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(0.5F, -0.5F)};
        float _Complex y[] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(-2.0F, 2.0F)};

        caxpby(3, alpha, x, 1, beta, y, 1);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(4.25F, 2.25F), 1.0E-6F), "caxpby y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(-1.25F, 1.5F), 1.0E-6F), "caxpby y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(-1.5F, -0.5F), 1.0E-6F), "caxpby y2");
    }

    TEST_CASE("cblas alias updates only embedded subset");
    {
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex beta = fc(0.0F, 0.0F);
        float _Complex x[] = {fc(9.0F, 9.0F), fc(1.0F, 2.0F), fc(8.0F, 8.0F), fc(-2.0F, 0.5F), fc(7.0F, 7.0F)};
        float _Complex y[] = {fc(6.0F, 6.0F), fc(4.0F, -1.0F), fc(5.0F, 5.0F), fc(-1.0F, 2.0F), fc(4.0F, 4.0F)};

        cblas_caxpby(2, &alpha, &x[1], 2, &beta, &y[1], 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(6.0F, 6.0F), 1.0E-6F), "cblas_caxpby guard 0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(1.0F, 2.0F), 1.0E-6F), "cblas_caxpby subset 1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(5.0F, 5.0F), 1.0E-6F), "cblas_caxpby guard 2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(-2.0F, 0.5F), 1.0E-6F), "cblas_caxpby subset 3");
        ASSERT_TRUE(ieee_equal_complex_float(y[4], fc(4.0F, 4.0F), 1.0E-6F), "cblas_caxpby guard 4");
    }

    TEST_CASE("special IEEE values propagate when beta is zero");
    {
        float _Complex alpha = fc(0.0F, 0.0F);
        float _Complex beta = fc(1.0F, 0.0F);
        float _Complex x[] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(-2.0F, 2.0F)};
        float _Complex y[] = {fc((float)INFINITY, 1.0F), fc((float)INFINITY, (float)-INFINITY), fc(-0.0F, FLT_TRUE_MIN)};
        float _Complex expected[] = {fc((float)INFINITY, 1.0F), fc((float)INFINITY, (float)-INFINITY), fc(-0.0F, FLT_TRUE_MIN)};

        caxpby(3, alpha, x, 1, beta, y, 1);
        ASSERT_TRUE(!isfinite(crealf(y[0])) || !isfinite(cimagf(y[0])), "caxpby IEEE y0");
        ASSERT_TRUE(!isfinite(crealf(y[1])) || !isfinite(cimagf(y[1])), "caxpby IEEE y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], expected[2], 0.0F), "caxpby IEEE y2");
    }

    TEST_CASE("zero length quick return leaves y unchanged");
    {
        float _Complex alpha = fc(1.5F, -0.5F);
        float _Complex beta = fc(-2.0F, 0.25F);
        float _Complex x[] = {fc(9.0F, 0.0F)};
        float _Complex y[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};
        float _Complex expected[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};

        cblas_caxpby(0, &alpha, x, 1, &beta, y, 1);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], expected[0], 0.0F), "cblas_caxpby quick return y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], expected[1], 0.0F), "cblas_caxpby quick return y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], expected[2], 0.0F), "cblas_caxpby quick return y2");
    }

    TEST_CASE("negative increments walk backward");
    {
        float _Complex alpha = fc(1.0F, -1.0F);
        float _Complex beta = fc(0.5F, 0.25F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(0.5F, -0.5F)};
        float _Complex y[] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(-2.0F, 2.0F)};

        caxpby(3, alpha, x, -1, beta, y, -1);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(4.25F, 2.25F), 1.0E-6F), "caxpby negative y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(-1.25F, 1.5F), 1.0E-6F), "caxpby negative y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(-1.5F, -0.5F), 1.0E-6F), "caxpby negative y2");
    }
}

int main(void) {
    srand(42);
    test_caxpby_basic();
    print_test_summary("caxpby");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}