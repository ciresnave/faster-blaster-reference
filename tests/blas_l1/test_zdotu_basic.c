/* Individual test for zdotu_ (double complex dot unconjugated) */
#include "../test_common.h"
#include <stdio.h>

extern double _Complex zdotu_(int *n, const double _Complex *zx, int *incx, const double _Complex *zy, int *incy);

static void assert_complex_close_d(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void test_zdotu_basic(void) {
    TEST_SUITE("zdotu_ basic");

    {
        TEST_CASE("zdotu: (1+1i)*(1+1i) = 0+2i (no conjugate)");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {1.0 + 1.0 * _Complex_I};
        double _Complex zy[1] = {1.0 + 1.0 * _Complex_I};
        double _Complex result = zdotu_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 0.0 + 2.0 * _Complex_I;
        assert_complex_close_d(result, expected, 1.0e-12, "single term self");
    }

    {
        TEST_CASE("zdotu: (2+0i)*(3+4i) = 6+8i");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex zy[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex result = zdotu_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 6.0 + 8.0 * _Complex_I;
        assert_complex_close_d(result, expected, 1.0e-12, "single term direct");
    }

    {
        TEST_CASE("zdotu: zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double _Complex zx[1] = {NAN - (INFINITY * _Complex_I)};
        double _Complex zy[1] = {INFINITY + (NAN * _Complex_I)};
        double _Complex result = zdotu_(&n, zx, &incx, zy, &incy);

        assert_complex_close_d(result, 0.0 + 0.0 * _Complex_I, 1.0e-12, "zero length");
    }

    {
        TEST_CASE("zdotu: negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double _Complex zx_storage[3] = {1.0 + 2.0 * _Complex_I, 20.0 + 0.0 * _Complex_I, 2.0 - 1.0 * _Complex_I};
        double _Complex zy_storage[3] = {4.0 - 1.0 * _Complex_I, 30.0 + 0.0 * _Complex_I, -1.0 + 3.0 * _Complex_I};
        double _Complex result = zdotu_(&n, zx_storage, &incx, zy_storage, &incy);

        assert_complex_close_d(result, 7.0 + 14.0 * _Complex_I, 1.0e-12, "negative stride");
    }

    {
        TEST_CASE("zdotu: offset windows accumulate only the embedded subset");
        int n = 2;
        int incx = 2;
        int incy = 2;
        double _Complex zx_storage[5] = {9.0 + 0.0 * _Complex_I, 1.0 + 2.0 * _Complex_I, -7.0 + 0.0 * _Complex_I,
                                         -2.0 + 1.0 * _Complex_I, 6.0 + 0.0 * _Complex_I};
        double _Complex zy_storage[5] = {8.0 + 0.0 * _Complex_I, 3.0 - 1.0 * _Complex_I, 7.0 + 0.0 * _Complex_I,
                                         0.5 + 4.0 * _Complex_I, -3.0 + 0.0 * _Complex_I};
        double _Complex result = zdotu_(&n, &zx_storage[1], &incx, &zy_storage[1], &incy);

        assert_complex_close_d(result, 0.0 - 2.5 * _Complex_I, 1.0e-12, "offset subset");
    }
}

int main(void) {
    srand(42);
    test_zdotu_basic();
    print_test_summary("zdotu_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
