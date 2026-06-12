/* Individual test for zscal_ (double complex scale by complex scalar) */
#include "../test_common.h"
#include <stdio.h>

extern void zscal_(int *n, const double _Complex *za, double _Complex *zx, int *incx);

static void assert_complex_close_d(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_complex_ieee_equal_d(double _Complex actual, double _Complex expected, double tol,
                                        const char *label) {
    ASSERT_TRUE(ieee_equal_complex_double(actual, expected, tol), label);
}

static void test_zscal_basic(void) {
    TEST_SUITE("zscal_ basic");

    {
        TEST_CASE("scale [(1+0i),(0+1i)] by (3+0i)");
        int n = 2;
        int incx = 1;
        double _Complex za = 3.0 + (0.0 * _Complex_I);
        double _Complex zx[2] = {1.0 + (0.0 * _Complex_I), 0.0 + (1.0 * _Complex_I)};

        zscal_(&n, &za, zx, &incx);
        assert_complex_close_d(zx[0], 3.0 + (0.0 * _Complex_I), 1.0e-12, "unit stride[0]");
        assert_complex_close_d(zx[1], 0.0 + (3.0 * _Complex_I), 1.0e-12, "unit stride[1]");
    }

    {
        TEST_CASE("scale [(2+2i)] by zero");
        int n = 1;
        int incx = 1;
        double _Complex za = 0.0 + (0.0 * _Complex_I);
        double _Complex zx[1] = {2.0 + (2.0 * _Complex_I)};

        zscal_(&n, &za, zx, &incx);
        assert_complex_close_d(zx[0], 0.0 + (0.0 * _Complex_I), 1.0e-12, "zero scale");
    }

    {
        TEST_CASE("special IEEE values propagate predictably");
        int n = 3;
        int incx = 1;
        double _Complex za = 1.0 + (0.0 * _Complex_I);
        double _Complex zx[3] = {NAN + (1.0 * _Complex_I), 2.0 + (NAN * _Complex_I),
                                 DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};
        double _Complex expected[3] = {NAN + (NAN * _Complex_I), NAN + (NAN * _Complex_I),
                                       DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};

        zscal_(&n, &za, zx, &incx);
        ASSERT_TRUE(compare_complex_double_array_ieee(zx, expected, 3, 0.0), "zscal IEEE propagation");
    }

    {
        TEST_CASE("zero length quick return leaves vector unchanged");
        int n = 0;
        int incx = 1;
        double _Complex za = 3.0 + (2.0 * _Complex_I);
        double _Complex zx[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        zscal_(&n, &za, zx, &incx);
        assert_complex_ieee_equal_d(zx[0], NAN - (0.0 * _Complex_I), 0.0, "zero n[0]");
        assert_complex_ieee_equal_d(zx[1], INFINITY - (INFINITY * _Complex_I), 0.0, "zero n[1]");
    }

    {
        TEST_CASE("negative strides scale reversed vectors correctly");
        int n = 2;
        int incx = -2;
        double _Complex za = 1.0 - (0.5 * _Complex_I);
        double _Complex zx_storage[3] = {1.0 + (1.0 * _Complex_I), 20.0 + (0.0 * _Complex_I), 2.0 - (1.0 * _Complex_I)};

        zscal_(&n, &za, zx_storage, &incx);
        assert_complex_close_d(zx_storage[2], 1.5 - (2.0 * _Complex_I), 1.0e-12, "neg stride first");
        assert_complex_close_d(zx_storage[0], 1.5 + (0.5 * _Complex_I), 1.0e-12, "neg stride second");
        assert_complex_close_d(zx_storage[1], 20.0 + (0.0 * _Complex_I), 1.0e-12, "neg stride guard");
    }

    {
        TEST_CASE("offset windows scale only the embedded subset");
        int n = 2;
        int incx = 2;
        double _Complex za = -0.5 + (1.0 * _Complex_I);
        double _Complex zx_storage[5] = {9.0 + (9.0 * _Complex_I), 1.0 + (0.5 * _Complex_I), -7.0 + (0.0 * _Complex_I),
                                         -2.0 + (3.0 * _Complex_I), 6.0 - (1.0 * _Complex_I)};

        zscal_(&n, &za, &zx_storage[1], &incx);
        assert_complex_close_d(zx_storage[1], -1.0 + (0.75 * _Complex_I), 1.0e-12, "offset first");
        assert_complex_close_d(zx_storage[3], -2.0 - (3.5 * _Complex_I), 1.0e-12, "offset second");
        assert_complex_close_d(zx_storage[0], 9.0 + (9.0 * _Complex_I), 1.0e-12, "offset guard before");
        assert_complex_close_d(zx_storage[2], -7.0 + (0.0 * _Complex_I), 1.0e-12, "offset guard middle");
        assert_complex_close_d(zx_storage[4], 6.0 - (1.0 * _Complex_I), 1.0e-12, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_zscal_basic();
    print_test_summary("zscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
