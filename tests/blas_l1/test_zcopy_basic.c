/* Individual test for zcopy_ (double complex copy) */
#include "../test_common.h"
#include <stdio.h>

extern void zcopy_(int *n, const double _Complex *zx, int *incx, double _Complex *zy, int *incy);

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

static void test_zcopy_basic(void) {
    TEST_SUITE("zcopy_ basic");

    {
        TEST_CASE("copy 2 double complex values unit stride");
        int n = 2;
        int incx = 1;
        int incy = 1;
        double _Complex zx[2] = {1.0 + (2.0 * _Complex_I), 3.0 + (4.0 * _Complex_I)};
        double _Complex zy[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zcopy_(&n, zx, &incx, zy, &incy);
        assert_complex_close_d(zy[0], zx[0], 1.0e-12, "unit stride[0]");
        assert_complex_close_d(zy[1], zx[1], 1.0e-12, "unit stride[1]");
    }

    {
        TEST_CASE("copy 1 double complex value");
        int n = 1;
        int incx = 1;
        int incy = 1;
        double _Complex zx[1] = {-5.0 + (12.0 * _Complex_I)};
        double _Complex zy[1] = {0.0 + (0.0 * _Complex_I)};

        zcopy_(&n, zx, &incx, zy, &incy);
        assert_complex_close_d(zy[0], zx[0], 1.0e-12, "single value");
    }

    {
        TEST_CASE("IEEE sentinels copy exactly");
        int n = 3;
        int incx = 1;
        int incy = 1;
        double _Complex zx[3] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I),
                                 DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};
        double _Complex zy[3] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};

        zcopy_(&n, zx, &incx, zy, &incy);
        ASSERT_TRUE(compare_complex_double_array_ieee(zy, zx, n, 0.0), "zcopy IEEE copy");
    }

    {
        TEST_CASE("zero length quick return leaves destination unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double _Complex zx[1] = {9.0 + (9.0 * _Complex_I)};
        double _Complex zy[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        zcopy_(&n, zx, &incx, zy, &incy);
        assert_complex_ieee_equal_d(zy[0], NAN - (0.0 * _Complex_I), 0.0, "zero n[0]");
        assert_complex_ieee_equal_d(zy[1], INFINITY - (INFINITY * _Complex_I), 0.0, "zero n[1]");
    }

    {
        TEST_CASE("negative strides copy reversed vectors correctly");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double _Complex zx_storage[3] = {1.0 + (2.0 * _Complex_I), 20.0 + (0.0 * _Complex_I),
                                         -3.0 + (1.0 * _Complex_I)};
        double _Complex zy_storage[3] = {0.0 + (0.0 * _Complex_I), 30.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zcopy_(&n, zx_storage, &incx, zy_storage, &incy);
        assert_complex_close_d(zy_storage[2], zx_storage[2], 1.0e-12, "neg stride first");
        assert_complex_close_d(zy_storage[0], zx_storage[0], 1.0e-12, "neg stride second");
        assert_complex_close_d(zy_storage[1], 30.0 + (0.0 * _Complex_I), 1.0e-12, "neg stride guard");
    }

    {
        TEST_CASE("offset windows copy only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        double _Complex zx_storage[5] = {9.0 + (9.0 * _Complex_I), 1.0 + (0.5 * _Complex_I), -7.0 + (0.0 * _Complex_I),
                                         -2.0 + (3.0 * _Complex_I), 6.0 - (1.0 * _Complex_I)};
        double _Complex zy_storage[5] = {8.0 + (8.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 7.0 + (7.0 * _Complex_I),
                                         0.0 + (0.0 * _Complex_I), -3.0 + (0.0 * _Complex_I)};

        zcopy_(&n, &zx_storage[1], &incx, &zy_storage[1], &incy);
        assert_complex_close_d(zy_storage[1], zx_storage[1], 1.0e-12, "offset first");
        assert_complex_close_d(zy_storage[3], zx_storage[3], 1.0e-12, "offset second");
        assert_complex_close_d(zy_storage[0], 8.0 + (8.0 * _Complex_I), 1.0e-12, "offset guard before");
        assert_complex_close_d(zy_storage[2], 7.0 + (7.0 * _Complex_I), 1.0e-12, "offset guard middle");
        assert_complex_close_d(zy_storage[4], -3.0 + (0.0 * _Complex_I), 1.0e-12, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_zcopy_basic();
    print_test_summary("zcopy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
