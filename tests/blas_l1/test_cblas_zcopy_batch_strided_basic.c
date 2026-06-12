#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x, double _Complex *y,
                                      int incy, long long stride_y, int batch_count);

static void assert_complex_double_equal(double _Complex actual, double _Complex expected, double tol,
                                        const char *label) {
    ASSERT_TRUE(ieee_equal_complex_double(actual, expected, tol), label);
}

static void test_cblas_zcopy_batch_strided_basic(void) {
    TEST_SUITE("cblas_zcopy_batch_strided basic");

    TEST_CASE("unit stride copies every strided batch");
    {
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(9.0, 9.0), zc(0.5, -0.5), zc(2.0, 1.0), zc(8.0, 8.0)};
        double _Complex y[] = {zc(7.0, 7.0), zc(6.0, 6.0), zc(5.0, 5.0), zc(4.0, 4.0), zc(3.0, 3.0), zc(2.0, 2.0)};

        cblas_zcopy_batch_strided(2, x, 1, 3, y, 1, 3, 2);
        assert_complex_double_equal(y[0], x[0], 1.0E-12, "cblas_zcopy_batch_strided unit 0");
        assert_complex_double_equal(y[1], x[1], 1.0E-12, "cblas_zcopy_batch_strided unit 1");
        assert_complex_double_equal(y[2], zc(5.0, 5.0), 1.0E-12, "cblas_zcopy_batch_strided guard 2");
        assert_complex_double_equal(y[3], x[3], 1.0E-12, "cblas_zcopy_batch_strided unit 3");
        assert_complex_double_equal(y[4], x[4], 1.0E-12, "cblas_zcopy_batch_strided unit 4");
        assert_complex_double_equal(y[5], zc(2.0, 2.0), 1.0E-12, "cblas_zcopy_batch_strided guard 5");
    }

    TEST_CASE("embedded subset windows preserve guards");
    {
        double _Complex x[] = {zc(1.0, 2.0), zc(9.0, 9.0), zc(-2.0, 0.5), zc(8.0, 8.0), zc(7.0, 7.0),
                               zc(4.0, -1.0), zc(6.0, 6.0), zc(-3.0, 2.0), zc(5.0, 5.0), zc(4.0, 4.0)};
        double _Complex y[] = {zc(-1.0, 0.0), zc(5.0, 5.0), zc(-2.0, 0.0), zc(5.0, 5.0), zc(5.0, 5.0),
                               zc(-3.0, 0.0), zc(4.0, 4.0), zc(-4.0, 0.0), zc(4.0, 4.0), zc(4.0, 4.0)};

        cblas_zcopy_batch_strided(2, x, 2, 5, y, 2, 5, 2);
        assert_complex_double_equal(y[0], x[0], 1.0E-12, "cblas_zcopy_batch_strided subset 0");
        assert_complex_double_equal(y[1], zc(5.0, 5.0), 1.0E-12, "cblas_zcopy_batch_strided guard 1");
        assert_complex_double_equal(y[2], x[2], 1.0E-12, "cblas_zcopy_batch_strided subset 2");
        assert_complex_double_equal(y[3], zc(5.0, 5.0), 1.0E-12, "cblas_zcopy_batch_strided guard 3");
        assert_complex_double_equal(y[4], zc(5.0, 5.0), 1.0E-12, "cblas_zcopy_batch_strided guard 4");
        assert_complex_double_equal(y[5], x[5], 1.0E-12, "cblas_zcopy_batch_strided subset 5");
        assert_complex_double_equal(y[6], zc(4.0, 4.0), 1.0E-12, "cblas_zcopy_batch_strided guard 6");
        assert_complex_double_equal(y[7], x[7], 1.0E-12, "cblas_zcopy_batch_strided subset 7");
        assert_complex_double_equal(y[8], zc(4.0, 4.0), 1.0E-12, "cblas_zcopy_batch_strided guard 8");
        assert_complex_double_equal(y[9], zc(4.0, 4.0), 1.0E-12, "cblas_zcopy_batch_strided guard 9");
    }

    TEST_CASE("special IEEE values copy exactly");
    {
        double _Complex x[] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-0.0, DBL_TRUE_MIN), zc(-DBL_TRUE_MIN, NAN),
                               zc(9.0, 9.0)};
        double _Complex y[] = {zc(1.0, 1.0), zc(2.0, 2.0), zc(3.0, 3.0), zc(4.0, 4.0), zc(7.0, 7.0)};

        cblas_zcopy_batch_strided(4, x, 1, 5, y, 1, 5, 1);
        ASSERT_TRUE(ieee_equal_complex_double(y[0], x[0], 0.0), "cblas_zcopy_batch_strided IEEE 0");
        ASSERT_TRUE(ieee_equal_complex_double(y[1], x[1], 0.0), "cblas_zcopy_batch_strided IEEE 1");
        ASSERT_TRUE(ieee_equal_complex_double(y[2], x[2], 0.0), "cblas_zcopy_batch_strided IEEE 2");
        ASSERT_TRUE(ieee_equal_complex_double(y[3], x[3], 0.0), "cblas_zcopy_batch_strided IEEE 3");
        ASSERT_TRUE(ieee_equal_complex_double(y[4], zc(7.0, 7.0), 1.0E-12), "cblas_zcopy_batch_strided IEEE guard");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double _Complex x[] = {zc(9.0, 0.0), zc(8.0, 1.0)};
        double _Complex y[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};
        double _Complex expected[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};

        cblas_zcopy_batch_strided(0, x, 1, 3, y, 1, 3, 2);
        cblas_zcopy_batch_strided(2, x, 1, 3, y, 1, 3, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 3, 0.0), "cblas_zcopy_batch_strided quick return");
    }

    TEST_CASE("negative increments walk backward within each strided batch");
    {
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(0.5, -0.5), zc(9.0, 9.0),
                               zc(2.0, 1.0), zc(-3.0, 2.0), zc(4.0, -1.0), zc(8.0, 8.0)};
        double _Complex y[] = {zc(7.0, 7.0), zc(6.0, 6.0), zc(5.0, 5.0), zc(4.0, 4.0),
                               zc(3.0, 3.0), zc(2.0, 2.0), zc(1.0, 1.0), zc(0.0, 0.0)};

        cblas_zcopy_batch_strided(3, x, -1, 4, y, -1, 4, 2);
        assert_complex_double_equal(y[0], x[0], 1.0E-12, "cblas_zcopy_batch_strided negative 0");
        assert_complex_double_equal(y[1], x[1], 1.0E-12, "cblas_zcopy_batch_strided negative 1");
        assert_complex_double_equal(y[2], x[2], 1.0E-12, "cblas_zcopy_batch_strided negative 2");
        assert_complex_double_equal(y[3], zc(4.0, 4.0), 1.0E-12, "cblas_zcopy_batch_strided negative guard 3");
        assert_complex_double_equal(y[4], x[4], 1.0E-12, "cblas_zcopy_batch_strided negative 4");
        assert_complex_double_equal(y[5], x[5], 1.0E-12, "cblas_zcopy_batch_strided negative 5");
        assert_complex_double_equal(y[6], x[6], 1.0E-12, "cblas_zcopy_batch_strided negative 6");
        assert_complex_double_equal(y[7], zc(0.0, 0.0), 1.0E-12, "cblas_zcopy_batch_strided negative guard 7");
    }
}

int main(void) {
    srand(42);
    test_cblas_zcopy_batch_strided_basic();
    print_test_summary("cblas_zcopy_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
