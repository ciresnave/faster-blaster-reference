#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x, float _Complex *y,
                                      int incy, long long stride_y, int batch_count);

static void assert_complex_float_equal(float _Complex actual, float _Complex expected, float tol, const char *label) {
    ASSERT_TRUE(ieee_equal_complex_float(actual, expected, tol), label);
}

static void test_cblas_ccopy_batch_strided_basic(void) {
    TEST_SUITE("cblas_ccopy_batch_strided basic");

    TEST_CASE("unit stride copies every strided batch");
    {
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(9.0F, 9.0F),
                              fc(0.5F, -0.5F), fc(2.0F, 1.0F), fc(8.0F, 8.0F)};
        float _Complex y[] = {fc(7.0F, 7.0F), fc(6.0F, 6.0F), fc(5.0F, 5.0F),
                              fc(4.0F, 4.0F), fc(3.0F, 3.0F), fc(2.0F, 2.0F)};

        cblas_ccopy_batch_strided(2, x, 1, 3, y, 1, 3, 2);
        assert_complex_float_equal(y[0], x[0], 1.0E-6F, "cblas_ccopy_batch_strided unit 0");
        assert_complex_float_equal(y[1], x[1], 1.0E-6F, "cblas_ccopy_batch_strided unit 1");
        assert_complex_float_equal(y[2], fc(5.0F, 5.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 2");
        assert_complex_float_equal(y[3], x[3], 1.0E-6F, "cblas_ccopy_batch_strided unit 3");
        assert_complex_float_equal(y[4], x[4], 1.0E-6F, "cblas_ccopy_batch_strided unit 4");
        assert_complex_float_equal(y[5], fc(2.0F, 2.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 5");
    }

    TEST_CASE("embedded subset windows preserve guards");
    {
        float _Complex x[] = {fc(1.0F, 2.0F), fc(9.0F, 9.0F), fc(-2.0F, 0.5F), fc(8.0F, 8.0F), fc(7.0F, 7.0F),
                              fc(4.0F, -1.0F), fc(6.0F, 6.0F), fc(-3.0F, 2.0F), fc(5.0F, 5.0F), fc(4.0F, 4.0F)};
        float _Complex y[] = {fc(-1.0F, 0.0F), fc(5.0F, 5.0F), fc(-2.0F, 0.0F), fc(5.0F, 5.0F), fc(5.0F, 5.0F),
                              fc(-3.0F, 0.0F), fc(4.0F, 4.0F), fc(-4.0F, 0.0F), fc(4.0F, 4.0F), fc(4.0F, 4.0F)};

        cblas_ccopy_batch_strided(2, x, 2, 5, y, 2, 5, 2);
        assert_complex_float_equal(y[0], x[0], 1.0E-6F, "cblas_ccopy_batch_strided subset 0");
        assert_complex_float_equal(y[1], fc(5.0F, 5.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 1");
        assert_complex_float_equal(y[2], x[2], 1.0E-6F, "cblas_ccopy_batch_strided subset 2");
        assert_complex_float_equal(y[3], fc(5.0F, 5.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 3");
        assert_complex_float_equal(y[4], fc(5.0F, 5.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 4");
        assert_complex_float_equal(y[5], x[5], 1.0E-6F, "cblas_ccopy_batch_strided subset 5");
        assert_complex_float_equal(y[6], fc(4.0F, 4.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 6");
        assert_complex_float_equal(y[7], x[7], 1.0E-6F, "cblas_ccopy_batch_strided subset 7");
        assert_complex_float_equal(y[8], fc(4.0F, 4.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 8");
        assert_complex_float_equal(y[9], fc(4.0F, 4.0F), 1.0E-6F, "cblas_ccopy_batch_strided guard 9");
    }

    TEST_CASE("special IEEE values copy exactly");
    {
        float _Complex x[] = {fc((float)NAN, -0.0F), fc((float)INFINITY, (float)-INFINITY),
                              fc(-0.0F, FLT_TRUE_MIN), fc(-FLT_TRUE_MIN, (float)NAN), fc(9.0F, 9.0F)};
        float _Complex y[] = {fc(1.0F, 1.0F), fc(2.0F, 2.0F), fc(3.0F, 3.0F), fc(4.0F, 4.0F), fc(7.0F, 7.0F)};

        cblas_ccopy_batch_strided(4, x, 1, 5, y, 1, 5, 1);
        ASSERT_TRUE(ieee_equal_complex_float(y[0], x[0], 0.0F), "cblas_ccopy_batch_strided IEEE 0");
        ASSERT_TRUE(ieee_equal_complex_float(y[1], x[1], 0.0F), "cblas_ccopy_batch_strided IEEE 1");
        ASSERT_TRUE(ieee_equal_complex_float(y[2], x[2], 0.0F), "cblas_ccopy_batch_strided IEEE 2");
        ASSERT_TRUE(ieee_equal_complex_float(y[3], x[3], 0.0F), "cblas_ccopy_batch_strided IEEE 3");
        ASSERT_TRUE(ieee_equal_complex_float(y[4], fc(7.0F, 7.0F), 1.0E-6F), "cblas_ccopy_batch_strided IEEE guard");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        float _Complex x[] = {fc(9.0F, 0.0F), fc(8.0F, 1.0F)};
        float _Complex y[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};
        float _Complex expected[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F), fc((float)INFINITY, (float)-INFINITY)};

        cblas_ccopy_batch_strided(0, x, 1, 3, y, 1, 3, 2);
        cblas_ccopy_batch_strided(2, x, 1, 3, y, 1, 3, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, expected, 3, 0.0F), "cblas_ccopy_batch_strided quick return");
    }

    TEST_CASE("negative increments walk backward within each strided batch");
    {
        float _Complex x[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(0.5F, -0.5F), fc(9.0F, 9.0F),
                              fc(2.0F, 1.0F), fc(-3.0F, 2.0F), fc(4.0F, -1.0F), fc(8.0F, 8.0F)};
        float _Complex y[] = {fc(7.0F, 7.0F), fc(6.0F, 6.0F), fc(5.0F, 5.0F), fc(4.0F, 4.0F),
                              fc(3.0F, 3.0F), fc(2.0F, 2.0F), fc(1.0F, 1.0F), fc(0.0F, 0.0F)};

        cblas_ccopy_batch_strided(3, x, -1, 4, y, -1, 4, 2);
        assert_complex_float_equal(y[0], x[0], 1.0E-6F, "cblas_ccopy_batch_strided negative 0");
        assert_complex_float_equal(y[1], x[1], 1.0E-6F, "cblas_ccopy_batch_strided negative 1");
        assert_complex_float_equal(y[2], x[2], 1.0E-6F, "cblas_ccopy_batch_strided negative 2");
        assert_complex_float_equal(y[3], fc(4.0F, 4.0F), 1.0E-6F, "cblas_ccopy_batch_strided negative guard 3");
        assert_complex_float_equal(y[4], x[4], 1.0E-6F, "cblas_ccopy_batch_strided negative 4");
        assert_complex_float_equal(y[5], x[5], 1.0E-6F, "cblas_ccopy_batch_strided negative 5");
        assert_complex_float_equal(y[6], x[6], 1.0E-6F, "cblas_ccopy_batch_strided negative 6");
        assert_complex_float_equal(y[7], fc(0.0F, 0.0F), 1.0E-6F, "cblas_ccopy_batch_strided negative guard 7");
    }
}

int main(void) {
    srand(42);
    test_cblas_ccopy_batch_strided_basic();
    print_test_summary("cblas_ccopy_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
