/* Individual test for zdotc_ (double complex dot conjugate) */
#include "../test_common.h"
#include <stdio.h>

extern double _Complex zdotc_(int *n, const double _Complex *zx, int *incx, const double _Complex *zy, int *incy);

static void assert_complex_close_d(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void test_zdotc_basic(void) {
    TEST_SUITE("zdotc_ basic");

    {
        TEST_CASE("zdotc: conj(1+0i)*(2+4i) = 1*(2+4i) = 2+4i");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex zy[1] = {2.0 + 4.0 * _Complex_I};
        double _Complex result = zdotc_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 2.0 + 4.0 * _Complex_I;
        assert_complex_close_d(result, expected, 1.0e-12, "single term");
    }

    {
        TEST_CASE("zdotc: conj(0+1i)*(0+1i) = (0-1i)*(0+1i) = 1+0i");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {0.0 + 1.0 * _Complex_I};
        double _Complex zy[1] = {0.0 + 1.0 * _Complex_I};
        double _Complex result = zdotc_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 1.0 + 0.0 * _Complex_I;
        assert_complex_close_d(result, expected, 1.0e-12, "pure imaginary");
    }

    {
        TEST_CASE("zdotc: zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double _Complex zx[1] = {NAN - (INFINITY * _Complex_I)};
        double _Complex zy[1] = {INFINITY + (NAN * _Complex_I)};
        double _Complex result = zdotc_(&n, zx, &incx, zy, &incy);

        assert_complex_close_d(result, 0.0 + 0.0 * _Complex_I, 1.0e-12, "zero length");
    }

    {
        TEST_CASE("zdotc: negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double _Complex zx_storage[3] = {1.0 + 2.0 * _Complex_I, 20.0 + 0.0 * _Complex_I, 2.0 - 1.0 * _Complex_I};
        double _Complex zy_storage[3] = {4.0 - 1.0 * _Complex_I, 30.0 + 0.0 * _Complex_I, -1.0 + 3.0 * _Complex_I};
        double _Complex result = zdotc_(&n, zx_storage, &incx, zy_storage, &incy);

        assert_complex_close_d(result, -3.0 - 4.0 * _Complex_I, 1.0e-12, "negative stride");
    }

    {
        TEST_CASE("zdotc: offset windows accumulate only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        double _Complex zx_storage[5] = {9.0 + 0.0 * _Complex_I, 1.0 + 2.0 * _Complex_I, -7.0 + 0.0 * _Complex_I,
                                         -2.0 + 1.0 * _Complex_I, 6.0 + 0.0 * _Complex_I};
        double _Complex zy_storage[5] = {8.0 + 0.0 * _Complex_I, 3.0 - 1.0 * _Complex_I, 7.0 + 0.0 * _Complex_I,
                                         0.5 + 4.0 * _Complex_I, -3.0 + 0.0 * _Complex_I};
        double _Complex result = zdotc_(&n, &zx_storage[1], &incx, &zy_storage[1], &incy);

        assert_complex_close_d(result, 4.0 - 15.5 * _Complex_I, 1.0e-12, "offset subset");
    }
}

int main(void) {
    srand(42);
    test_zdotc_basic();
    print_test_summary("zdotc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
