#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_caxpy_batch_strided(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                                      long long stride_x, float _Complex *y, int incy, long long stride_y,
                                      int batch_count);

static void test_cblas_caxpy_batch_strided_basic(void) {
    TEST_SUITE("cblas_caxpy_batch_strided basic");

    TEST_CASE("unit stride complex updates every strided batch");
    {
        float _Complex alpha = fc(1.0F, -1.0F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(9.0F, 9.0F),
                              fc(0.5F, -0.5F), fc(2.0F, 1.0F), fc(8.0F, 8.0F)};
        float _Complex y[] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(5.0F, 5.0F),
                              fc(-2.0F, 2.0F), fc(1.0F, -3.0F), fc(6.0F, 6.0F)};

        cblas_caxpy_batch_strided(2, &alpha, x, 1, 3, y, 1, 3, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(6.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch_strided y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(-1.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch_strided y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(5.0F, 5.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(-2.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch_strided y3");
        ASSERT_TRUE(ieee_equal_complex_float(y[4], fc(4.0F, -4.0F), 1.0E-6F), "cblas_caxpy_batch_strided y4");
        ASSERT_TRUE(ieee_equal_complex_float(y[5], fc(6.0F, 6.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 5");
    }

    TEST_CASE("embedded subset updates respect per-batch stride windows");
    {
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(9.0F, 9.0F), fc(-2.0F, 0.5F), fc(8.0F, 8.0F), fc(7.0F, 7.0F),
                              fc(4.0F, -1.0F), fc(7.0F, 7.0F), fc(-3.0F, 2.0F), fc(6.0F, 6.0F), fc(5.0F, 5.0F)};
        float _Complex y[] = {fc(4.0F, -1.0F), fc(5.0F, 5.0F), fc(-1.0F, 2.0F), fc(6.0F, 6.0F), fc(7.0F, 7.0F),
                              fc(2.0F, 3.0F), fc(7.0F, 7.0F), fc(6.0F, -1.0F), fc(8.0F, 8.0F), fc(9.0F, 9.0F)};

        cblas_caxpy_batch_strided(2, &alpha, x, 2, 5, y, 2, 5, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(5.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch_strided subset 0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(5.0F, 5.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(-3.0F, 2.5F), 1.0E-6F), "cblas_caxpy_batch_strided subset 2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(6.0F, 6.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 3");
        ASSERT_TRUE(ieee_equal_complex_float(y[4], fc(7.0F, 7.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 4");
        ASSERT_TRUE(ieee_equal_complex_float(y[5], fc(6.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch_strided subset 5");
        ASSERT_TRUE(ieee_equal_complex_float(y[6], fc(7.0F, 7.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 6");
        ASSERT_TRUE(ieee_equal_complex_float(y[7], fc(3.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch_strided subset 7");
        ASSERT_TRUE(ieee_equal_complex_float(y[8], fc(8.0F, 8.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 8");
        ASSERT_TRUE(ieee_equal_complex_float(y[9], fc(9.0F, 9.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 9");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes");
    {
        float _Complex alpha = fc(1.0F, 0.0F);
        float _Complex x[] = {fc((float)INFINITY, 1.0F), fc((float)NAN, (float)-INFINITY), fc(-0.0F, FLT_TRUE_MIN), fc(9.0F, 9.0F)};
        float _Complex y[] = {fc(1.0F, 1.0F), fc(2.0F, 2.0F), fc(3.0F, -0.0F), fc(7.0F, 7.0F)};

        cblas_caxpy_batch_strided(3, &alpha, x, 1, 4, y, 1, 4, 1);
        ASSERT_TRUE(!isfinite(crealf(y[0])) || !isfinite(cimagf(y[0])), "cblas_caxpy_batch_strided IEEE y0");
        ASSERT_TRUE(!isfinite(crealf(y[1])) || !isfinite(cimagf(y[1])), "cblas_caxpy_batch_strided IEEE y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(3.0F, FLT_TRUE_MIN), 0.0F), "cblas_caxpy_batch_strided IEEE y2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(7.0F, 7.0F), 1.0E-6F), "cblas_caxpy_batch_strided guard 3");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        float _Complex alpha = fc(1.5F, -0.5F);
        float _Complex x[] = {fc(9.0F, 0.0F), fc(8.0F, 1.0F)};
        float _Complex y[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};
        float _Complex expected[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};

        cblas_caxpy_batch_strided(0, &alpha, x, 1, 3, y, 1, 3, 2);
        cblas_caxpy_batch_strided(2, &alpha, x, 1, 3, y, 1, 3, 0);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], expected[0], 0.0F), "cblas_caxpy_batch_strided quick return y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], expected[1], 0.0F), "cblas_caxpy_batch_strided quick return y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], expected[2], 0.0F), "cblas_caxpy_batch_strided quick return y2");
    }

    TEST_CASE("negative increments walk backward within each strided batch");
    {
        float _Complex alpha = fc(1.0F, -1.0F);
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(9.0F, 9.0F),
                              fc(0.5F, -0.5F), fc(2.0F, 1.0F), fc(8.0F, 8.0F)};
        float _Complex y[] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(5.0F, 5.0F),
                              fc(-2.0F, 2.0F), fc(1.0F, -3.0F), fc(6.0F, 6.0F)};

        cblas_caxpy_batch_strided(2, &alpha, x, -1, 3, y, -1, 3, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], fc(6.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch_strided negative y0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], fc(-1.0F, 2.0F), 1.0E-6F), "cblas_caxpy_batch_strided negative y1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], fc(5.0F, 5.0F), 1.0E-6F), "cblas_caxpy_batch_strided negative guard 2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], fc(-2.0F, 1.0F), 1.0E-6F), "cblas_caxpy_batch_strided negative y3");
        ASSERT_TRUE(ieee_equal_complex_float(y[4], fc(4.0F, -4.0F), 1.0E-6F), "cblas_caxpy_batch_strided negative y4");
        ASSERT_TRUE(ieee_equal_complex_float(y[5], fc(6.0F, 6.0F), 1.0E-6F), "cblas_caxpy_batch_strided negative guard 5");
    }
}

int main(void) {
    srand(42);
    test_cblas_caxpy_batch_strided_basic();
    print_test_summary("cblas_caxpy_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
