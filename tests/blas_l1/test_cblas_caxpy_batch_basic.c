#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_caxpy_batch(int n, const float _Complex *alpha, const float _Complex *x, int incx, float _Complex *y,
                              int incy, int batch_count);

static void test_cblas_caxpy_batch_basic(void) {
    TEST_SUITE("cblas_caxpy_batch basic");

    TEST_CASE("unit stride complex updates every batch");
    {
        float _Complex alpha = fc(1.0F, -1.0F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(0.5F, -0.5F), fc(2.0F, 1.0F)};
        float _Complex y[] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(-2.0F, 2.0F), fc(1.0F, -3.0F)};

        cblas_caxpy_batch(2, &alpha, x, 1, y, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(6.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(-1.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(-2.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch y2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(4.0F, -4.0F), 1.0E-6F), "cblas_caxpy_batch y3");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(9.0F, 9.0F), fc(-2.0F, 0.5F), fc(8.0F, 8.0F),
                              fc(4.0F, -1.0F), fc(7.0F, 7.0F), fc(-3.0F, 2.0F), fc(6.0F, 6.0F)};
        float _Complex y[] = {fc(4.0F, -1.0F), fc(5.0F, 5.0F), fc(-1.0F, 2.0F), fc(6.0F, 6.0F),
                              fc(2.0F, 3.0F), fc(7.0F, 7.0F), fc(6.0F, -1.0F), fc(8.0F, 8.0F)};

        cblas_caxpy_batch(2, &alpha, x, 2, y, 2, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(5.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch subset 0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(5.0F, 5.0F), 1.0E-6F), "cblas_caxpy_batch guard 1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(-3.0F, 2.5F), 1.0E-6F), "cblas_caxpy_batch subset 2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(6.0F, 6.0F), 1.0E-6F), "cblas_caxpy_batch guard 3");
        ASSERT_TRUE(ieee_equal_complex_float(y[4], fc(6.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch subset 4");
        ASSERT_TRUE(ieee_equal_complex_float(y[5], fc(7.0F, 7.0F), 1.0E-6F), "cblas_caxpy_batch guard 5");
        ASSERT_TRUE(ieee_equal_complex_float(y[6], fc(3.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch subset 6");
        ASSERT_TRUE(ieee_equal_complex_float(y[7], fc(8.0F, 8.0F), 1.0E-6F), "cblas_caxpy_batch guard 7");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes");
    {
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex x[] = {fc((float)INFINITY, 1.0F), fc((float)NAN, (float)-INFINITY), fc(-0.0F, FLT_TRUE_MIN)};
        float _Complex y[] = {fc(1.0F, 1.0F), fc(2.0F, 2.0F), fc(3.0F, -0.0F)};

        cblas_caxpy_batch(3, &alpha, x, 1, y, 1, 1);
        ASSERT_TRUE(!isfinite(crealf(y[0])) || !isfinite(cimagf(y[0])), "cblas_caxpy_batch IEEE y0");
        ASSERT_TRUE(!isfinite(crealf(y[1])) || !isfinite(cimagf(y[1])), "cblas_caxpy_batch IEEE y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(3.0F, FLT_TRUE_MIN), 0.0F), "cblas_caxpy_batch IEEE y2");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        float _Complex alpha = fc(1.5F, -0.5F);
        float _Complex x[] = {fc(9.0F, 0.0F), fc(8.0F, 1.0F)};
        float _Complex y[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};
        float _Complex expected[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};

        cblas_caxpy_batch(0, &alpha, x, 1, y, 1, 2);
        cblas_caxpy_batch(2, &alpha, x, 1, y, 1, 0);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], expected[0], 0.0F), "cblas_caxpy_batch quick return y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], expected[1], 0.0F), "cblas_caxpy_batch quick return y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], expected[2], 0.0F), "cblas_caxpy_batch quick return y2");
    }

    TEST_CASE("negative increments walk backward within each batch");
    {
        float _Complex alpha = fc(1.0F, -1.0F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(0.5F, -0.5F), fc(2.0F, 1.0F)};
        float _Complex y[] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(-2.0F, 2.0F), fc(1.0F, -3.0F)};

        cblas_caxpy_batch(2, &alpha, x, -1, y, -1, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(6.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch negative y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(-1.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch negative y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(-2.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch negative y2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(4.0F, -4.0F), 1.0E-6F), "cblas_caxpy_batch negative y3");
    }
}

int main(void) {
    srand(42);
    test_cblas_caxpy_batch_basic();
    print_test_summary("cblas_caxpy_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
