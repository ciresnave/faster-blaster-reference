#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count);

static void assert_complex_double_equal(double _Complex actual, double _Complex expected, double tol,
                                        const char *label) {
    ASSERT_TRUE(ieee_equal_complex_double(actual, expected, tol), label);
}

static void test_cblas_zcopy_batch_basic(void) {
    TEST_SUITE("cblas_zcopy_batch basic");

    TEST_CASE("unit stride copies every batch");
    {
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(0.5, -0.5), zc(2.0, 1.0)};
        double _Complex y[] = {zc(9.0, 9.0), zc(8.0, 8.0), zc(7.0, 7.0), zc(6.0, 6.0)};

        cblas_zcopy_batch(2, x, 1, y, 1, 2);
        assert_complex_double_equal(y[0], x[0], 1.0E-12, "cblas_zcopy_batch unit 0");
        assert_complex_double_equal(y[1], x[1], 1.0E-12, "cblas_zcopy_batch unit 1");
        assert_complex_double_equal(y[2], x[2], 1.0E-12, "cblas_zcopy_batch unit 2");
        assert_complex_double_equal(y[3], x[3], 1.0E-12, "cblas_zcopy_batch unit 3");
    }

    TEST_CASE("embedded subset windows preserve guards");
    {
        double _Complex x[] = {zc(1.0, 2.0), zc(9.0, 9.0), zc(-2.0, 0.5), zc(8.0, 8.0),
                               zc(4.0, -1.0), zc(7.0, 7.0), zc(-3.0, 2.0), zc(6.0, 6.0)};
        double _Complex y[] = {zc(-1.0, 0.0), zc(5.0, 5.0), zc(-2.0, 0.0), zc(5.0, 5.0),
                               zc(-3.0, 0.0), zc(4.0, 4.0), zc(-4.0, 0.0), zc(4.0, 4.0)};

        cblas_zcopy_batch(2, x, 2, y, 2, 2);
        assert_complex_double_equal(y[0], x[0], 1.0E-12, "cblas_zcopy_batch subset 0");
        assert_complex_double_equal(y[1], zc(5.0, 5.0), 1.0E-12, "cblas_zcopy_batch guard 1");
        assert_complex_double_equal(y[2], x[2], 1.0E-12, "cblas_zcopy_batch subset 2");
        assert_complex_double_equal(y[3], zc(5.0, 5.0), 1.0E-12, "cblas_zcopy_batch guard 3");
        assert_complex_double_equal(y[4], x[4], 1.0E-12, "cblas_zcopy_batch subset 4");
        assert_complex_double_equal(y[5], zc(4.0, 4.0), 1.0E-12, "cblas_zcopy_batch guard 5");
        assert_complex_double_equal(y[6], x[6], 1.0E-12, "cblas_zcopy_batch subset 6");
        assert_complex_double_equal(y[7], zc(4.0, 4.0), 1.0E-12, "cblas_zcopy_batch guard 7");
    }

    TEST_CASE("special IEEE values copy exactly");
    {
        double _Complex x[] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-0.0, DBL_TRUE_MIN), zc(-DBL_TRUE_MIN, NAN)};
        double _Complex y[] = {zc(1.0, 1.0), zc(2.0, 2.0), zc(3.0, 3.0), zc(4.0, 4.0)};

        cblas_zcopy_batch(2, x, 1, y, 1, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, x, 4, 0.0), "cblas_zcopy_batch IEEE copy");
    }

    TEST_CASE("non-positive sizes leave all batches unchanged");
    {
        double _Complex x[] = {zc(9.0, 0.0), zc(8.0, 1.0)};
        double _Complex y[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};
        double _Complex expected[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -INFINITY)};

        cblas_zcopy_batch(0, x, 1, y, 1, 2);
        cblas_zcopy_batch(2, x, 1, y, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, expected, 3, 0.0), "cblas_zcopy_batch quick return");
    }

    TEST_CASE("negative increments walk backward within each batch");
    {
        double _Complex x[] = {zc(1.0, 2.0), zc(-1.0, 0.0), zc(0.5, -0.5), zc(2.0, 1.0), zc(-3.0, 2.0), zc(4.0, -1.0)};
        double _Complex y[] = {zc(9.0, 9.0), zc(8.0, 8.0), zc(7.0, 7.0), zc(6.0, 6.0), zc(5.0, 5.0), zc(4.0, 4.0)};

        cblas_zcopy_batch(3, x, -1, y, -1, 2);
        assert_complex_double_equal(y[0], x[0], 1.0E-12, "cblas_zcopy_batch negative 0");
        assert_complex_double_equal(y[1], x[1], 1.0E-12, "cblas_zcopy_batch negative 1");
        assert_complex_double_equal(y[2], x[2], 1.0E-12, "cblas_zcopy_batch negative 2");
        assert_complex_double_equal(y[3], x[3], 1.0E-12, "cblas_zcopy_batch negative 3");
        assert_complex_double_equal(y[4], x[4], 1.0E-12, "cblas_zcopy_batch negative 4");
        assert_complex_double_equal(y[5], x[5], 1.0E-12, "cblas_zcopy_batch negative 5");
    }
}

int main(void) {
    srand(42);
    test_cblas_zcopy_batch_basic();
    print_test_summary("cblas_zcopy_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
