/* Deterministic tests for zdrscl_. */
#include "../test_common.h"

extern void zdrscl_(int *n, double *alpha, double _Complex *x, int *incx);

static void test_zdrscl_basic(void) {
    TEST_SUITE("zdrscl_ basic");

    TEST_CASE("Rescales a contiguous complex double vector");
    {
        int n = 2;
        double alpha = 4.0;
        double _Complex x[2] = {cset(6.0, -10.0), cset(14.0, 18.0)};
        int incx = 1;

        zdrscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_DBL(creal(x[0]), 1.5, 1.0e-12, "zdrscl_ scales real part of x(1)");
        ASSERT_EQ_DBL(cimag(x[0]), -2.5, 1.0e-12, "zdrscl_ scales imag part of x(1)");
        ASSERT_EQ_DBL(creal(x[1]), 3.5, 1.0e-12, "zdrscl_ scales real part of x(2)");
        ASSERT_EQ_DBL(cimag(x[1]), 4.5, 1.0e-12, "zdrscl_ scales imag part of x(2)");
    }

    TEST_CASE("Rescales a strided complex double vector without overflow");
    {
        int n = 2;
        double alpha = 1.0e-300;
        double _Complex x[3] = {cset(1.0e-300, -2.0e-300), cset(8.0, 9.0), cset(3.0e-300, 4.0e-300)};
        int incx = 2;

        zdrscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0e-12, "zdrscl_ scales strided real part of x(1)");
        ASSERT_EQ_DBL(cimag(x[0]), -2.0, 1.0e-12, "zdrscl_ scales strided imag part of x(1)");
        ASSERT_EQ_DBL(creal(x[2]), 3.0, 1.0e-12, "zdrscl_ scales strided real part of x(2)");
        ASSERT_EQ_DBL(cimag(x[2]), 4.0, 1.0e-12, "zdrscl_ scales strided imag part of x(2)");
        ASSERT_EQ_DBL(creal(x[1]), 8.0, 0.0, "zdrscl_ leaves padding real part untouched");
        ASSERT_EQ_DBL(cimag(x[1]), 9.0, 0.0, "zdrscl_ leaves padding imag part untouched");
    }
}

int main(void) {
    srand(42);
    test_zdrscl_basic();
    print_test_summary("zdrscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
