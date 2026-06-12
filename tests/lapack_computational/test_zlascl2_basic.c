/* Deterministic tests for zlascl2_. */
#include "../test_common.h"
#include <blas_reference.h>

static void assert_complex_eq(double _Complex actual, double expected_real, double expected_imag, double tol,
                              const char *label) {
    ASSERT_EQ_DBL(__real__ actual, expected_real, tol, label);
    ASSERT_EQ_DBL(__imag__ actual, expected_imag, tol, label);
}

static void test_zlascl2_basic(void) {
    TEST_SUITE("zlascl2_ basic");

    TEST_CASE("scales each complex column and leaves padding rows untouched");
    {
        int m = 2;
        int n = 3;
        int ldx = 3;
        double d[3] = {2.0, -1.0, 0.5};
        double _Complex x[9] = {cset(1.0, 1.0),   cset(2.0, 2.0), cset(90.0, 90.0), cset(3.0, 3.0),  cset(4.0, 4.0),
                                cset(80.0, 80.0), cset(5.0, 5.0), cset(6.0, 6.0),   cset(70.0, 70.0)};

        zlascl2_(&m, &n, d, x, &ldx);

        assert_complex_eq(x[0], 2.0, 2.0, 1.0e-12, "zlascl2_ col 0 row 0");
        assert_complex_eq(x[1], 4.0, 4.0, 1.0e-12, "zlascl2_ col 0 row 1");
        assert_complex_eq(x[2], 90.0, 90.0, 0.0, "zlascl2_ col 0 padding");
        assert_complex_eq(x[3], -3.0, -3.0, 1.0e-12, "zlascl2_ col 1 row 0");
        assert_complex_eq(x[4], -4.0, -4.0, 1.0e-12, "zlascl2_ col 1 row 1");
        assert_complex_eq(x[5], 80.0, 80.0, 0.0, "zlascl2_ col 1 padding");
        assert_complex_eq(x[6], 2.5, 2.5, 1.0e-12, "zlascl2_ col 2 row 0");
        assert_complex_eq(x[7], 3.0, 3.0, 1.0e-12, "zlascl2_ col 2 row 1");
        assert_complex_eq(x[8], 70.0, 70.0, 0.0, "zlascl2_ col 2 padding");
    }

    TEST_CASE("zero dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 2;
        int ldx = 2;
        double d[2] = {3.0, 4.0};
        double _Complex x[4] = {cset(7.0, 1.0), cset(8.0, 2.0), cset(9.0, 3.0), cset(10.0, 4.0)};

        zlascl2_(&m, &n, d, x, &ldx);

        assert_complex_eq(x[0], 7.0, 1.0, 0.0, "zlascl2_ zero m x[0]");
        assert_complex_eq(x[1], 8.0, 2.0, 0.0, "zlascl2_ zero m x[1]");
        assert_complex_eq(x[2], 9.0, 3.0, 0.0, "zlascl2_ zero m x[2]");
        assert_complex_eq(x[3], 10.0, 4.0, 0.0, "zlascl2_ zero m x[3]");
    }
}

int main(void) {
    srand(42);
    test_zlascl2_basic();
    print_test_summary("zlascl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
