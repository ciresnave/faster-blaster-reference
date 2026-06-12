/* Individual test for zaxpy_ (double complex AXPY) */
#include "../test_common.h"
#include <stdio.h>
#include <string.h>

extern void zaxpy_(int *n, const double _Complex *za, const double _Complex *zx, int *incx, double _Complex *zy,
                   int *incy);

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

static void test_zaxpy_basic(void) {
    TEST_SUITE("zaxpy_ basic");

    {
        TEST_CASE("n=2, alpha=3+0i, x=[(1+2i),(3+4i)], y=[(0+0i),(0+0i)]");
        int n = 2;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 3.0 + (0.0 * _Complex_I);
        double _Complex zx[2] = {1.0 + (2.0 * _Complex_I), 3.0 + (4.0 * _Complex_I)};
        double _Complex zy[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex exp0 = 3.0 + (6.0 * _Complex_I);
        double _Complex exp1 = 9.0 + (12.0 * _Complex_I);

        zaxpy_(&n, &alpha, zx, &incx, zy, &incy);
        assert_complex_close_d(zy[0], exp0, 1.0e-12, "zy[0]");
        assert_complex_close_d(zy[1], exp1, 1.0e-12, "zy[1]");
    }

    {
        TEST_CASE("n=1, alpha=1+0i, identity addition");
        int n = 1;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 1.0 + (0.0 * _Complex_I);
        double _Complex zx[1] = {2.0 + (3.0 * _Complex_I)};
        double _Complex zy[1] = {1.0 + (1.0 * _Complex_I)};
        double _Complex expected = 3.0 + (4.0 * _Complex_I);

        zaxpy_(&n, &alpha, zx, &incx, zy, &incy);
        assert_complex_close_d(zy[0], expected, 1.0e-12, "single element");
    }

    {
        TEST_CASE("zero alpha leaves y unchanged");
        int n = 3;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 0.0 + (0.0 * _Complex_I);
        double _Complex zx[3] = {1.0 + (2.0 * _Complex_I), -3.0 + (0.5 * _Complex_I), 2.0 - (1.0 * _Complex_I)};
        double _Complex zy[3] = {0.5 - (1.0 * _Complex_I), 4.0 + (2.0 * _Complex_I), -2.0 + (3.0 * _Complex_I)};
        double _Complex expected[3];

        memcpy(expected, zy, sizeof(zy));
        zaxpy_(&n, &alpha, zx, &incx, zy, &incy);
        assert_complex_close_d(zy[0], expected[0], 1.0e-12, "zero alpha[0]");
        assert_complex_close_d(zy[1], expected[1], 1.0e-12, "zero alpha[1]");
        assert_complex_close_d(zy[2], expected[2], 1.0e-12, "zero alpha[2]");
    }

    {
        TEST_CASE("special IEEE values propagate elementwise");
        int n = 3;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 1.0 + (0.0 * _Complex_I);
        double _Complex zx[3] = {NAN + (1.0 * _Complex_I), 2.0 + (NAN * _Complex_I),
                                 DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};
        double _Complex zy[3] = {1.0 + (2.0 * _Complex_I), -3.0 + (4.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex expected[3] = {NAN + (NAN * _Complex_I), NAN + (NAN * _Complex_I),
                                       DBL_TRUE_MIN - (DBL_TRUE_MIN * _Complex_I)};

        zaxpy_(&n, &alpha, zx, &incx, zy, &incy);
        ASSERT_TRUE(compare_complex_double_array_ieee(zy, expected, n, 0.0), "zaxpy IEEE propagation");
    }

    {
        TEST_CASE("zero length quick return preserves IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 2.0 - (1.0 * _Complex_I);
        double _Complex zx[1] = {3.0 + (4.0 * _Complex_I)};
        double _Complex zy[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};
        double _Complex expected[2] = {NAN - (0.0 * _Complex_I), INFINITY - (INFINITY * _Complex_I)};

        zaxpy_(&n, &alpha, zx, &incx, zy, &incy);
        assert_complex_ieee_equal_d(zy[0], expected[0], 0.0, "zaxpy quick return[0]");
        assert_complex_ieee_equal_d(zy[1], expected[1], 0.0, "zaxpy quick return[1]");
    }

    {
        TEST_CASE("negative strides update reversed vectors correctly");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double _Complex alpha = 1.0 - (0.5 * _Complex_I);
        double _Complex zx_storage[3] = {1.0 + (1.0 * _Complex_I), 20.0 + (0.0 * _Complex_I), 2.0 - (1.0 * _Complex_I)};
        double _Complex zy_storage[3] = {0.5 + (0.0 * _Complex_I), 30.0 + (0.0 * _Complex_I),
                                         -1.0 + (2.0 * _Complex_I)};

        zaxpy_(&n, &alpha, zx_storage, &incx, zy_storage, &incy);
        assert_complex_close_d(zy_storage[2], 0.5 + (0.0 * _Complex_I), 1.0e-12, "neg stride first");
        assert_complex_close_d(zy_storage[0], 2.0 + (0.5 * _Complex_I), 1.0e-12, "neg stride second");
        assert_complex_close_d(zy_storage[1], 30.0 + (0.0 * _Complex_I), 1.0e-12, "neg stride guard");
    }

    {
        TEST_CASE("offset windows update only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        double _Complex alpha = -0.5 + (1.0 * _Complex_I);
        double _Complex zx_storage[5] = {9.0 + (9.0 * _Complex_I), 1.0 + (0.0 * _Complex_I), -7.0 + (4.0 * _Complex_I),
                                         -2.0 + (1.0 * _Complex_I), 6.0 - (3.0 * _Complex_I)};
        double _Complex zy_storage[5] = {8.0 + (8.0 * _Complex_I), 0.5 - (0.5 * _Complex_I), 7.0 + (7.0 * _Complex_I),
                                         1.0 + (2.0 * _Complex_I), -3.0 + (0.0 * _Complex_I)};

        zaxpy_(&n, &alpha, &zx_storage[1], &incx, &zy_storage[1], &incy);
        assert_complex_close_d(zy_storage[1], 0.0 + (0.5 * _Complex_I), 1.0e-12, "offset first");
        assert_complex_close_d(zy_storage[3], 1.0 - (0.5 * _Complex_I), 1.0e-12, "offset second");
        assert_complex_close_d(zy_storage[0], 8.0 + (8.0 * _Complex_I), 1.0e-12, "offset guard before");
        assert_complex_close_d(zy_storage[2], 7.0 + (7.0 * _Complex_I), 1.0e-12, "offset guard middle");
        assert_complex_close_d(zy_storage[4], -3.0 + (0.0 * _Complex_I), 1.0e-12, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_zaxpy_basic();
    print_test_summary("zaxpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
