/* Deterministic tests for zlar2v_. */
#include "../test_common.h"

extern void zlar2v_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *incx, double *c,
                    double _Complex *s, int *incc);

static void assert_complex_eq(double _Complex actual, double expected_real, double expected_imag, double tol,
                              const char *label) {
    ASSERT_EQ_DBL(__real__ actual, expected_real, tol, label);
    ASSERT_EQ_DBL(__imag__ actual, expected_imag, tol, label);
}

static void test_zlar2v_basic(void) {
    TEST_SUITE("zlar2v_ basic");

    TEST_CASE("applies the documented Hermitian rotation formulas");
    {
        int n = 1;
        int incx = 1;
        int incc = 1;
        double _Complex x[1] = {cset(1.0, 2.0)};
        double _Complex y[1] = {cset(3.0, 4.0)};
        double _Complex z[1] = {cset(5.0, 6.0)};
        double c[1] = {2.0};
        double _Complex s[1] = {cset(1.0, 1.0)};

        zlar2v_(&n, x, y, z, &incx, c, s, &incc);

        assert_complex_eq(x[0], 13.0, 3.0, 1.0e-12, "zlar2v_ updates x from old x and conj(z)");
        assert_complex_eq(y[0], 17.0, 9.0, 1.0e-12, "zlar2v_ updates y from old y and z");
        assert_complex_eq(z[0], 11.0, 9.0, 1.0e-12, "zlar2v_ updates z from old x");
    }

    TEST_CASE("honors non-unit strides for all vectors and coefficients");
    {
        int n = 2;
        int incx = 2;
        int incc = 2;
        double _Complex x[4] = {cset(1.0, 1.0), cset(90.0, 90.0), cset(2.0, -1.0), cset(80.0, 80.0)};
        double _Complex y[4] = {cset(2.0, 0.0), cset(70.0, 70.0), cset(-1.0, 2.0), cset(60.0, 60.0)};
        double _Complex z[4] = {cset(3.0, 4.0), cset(50.0, 50.0), cset(1.0, -3.0), cset(40.0, 40.0)};
        double c[4] = {1.0, 30.0, 0.0, 20.0};
        double _Complex s[4] = {cset(0.0, 1.0), cset(10.0, 10.0), cset(1.0, 0.0), cset(5.0, 5.0)};

        zlar2v_(&n, x, y, z, &incx, c, s, &incc);

        assert_complex_eq(x[0], 5.0, 4.0, 1.0e-12, "zlar2v_ strided x[0]");
        assert_complex_eq(y[0], 6.0, -3.0, 1.0e-12, "zlar2v_ strided y[0]");
        assert_complex_eq(z[0], 4.0, 3.0, 1.0e-12, "zlar2v_ strided z[0]");
        assert_complex_eq(x[2], 1.0, 3.0, 1.0e-12, "zlar2v_ strided x[2]");
        assert_complex_eq(y[2], 1.0, -3.0, 1.0e-12, "zlar2v_ strided y[2]");
        assert_complex_eq(z[2], -2.0, 1.0, 1.0e-12, "zlar2v_ strided z[2]");
        assert_complex_eq(x[1], 90.0, 90.0, 0.0, "zlar2v_ leaves skipped x entries untouched");
        assert_complex_eq(y[1], 70.0, 70.0, 0.0, "zlar2v_ leaves skipped y entries untouched");
        assert_complex_eq(z[1], 50.0, 50.0, 0.0, "zlar2v_ leaves skipped z entries untouched");
        ASSERT_EQ_DBL(c[1], 30.0, 0.0, "zlar2v_ leaves skipped c entries untouched");
        assert_complex_eq(s[1], 10.0, 10.0, 0.0, "zlar2v_ leaves skipped s entries untouched");
    }

    TEST_CASE("zero length quick return preserves buffers");
    {
        int n = 0;
        int incx = 1;
        int incc = 1;
        double _Complex x[1] = {cset(9.0, 1.0)};
        double _Complex y[1] = {cset(8.0, 2.0)};
        double _Complex z[1] = {cset(7.0, 3.0)};
        double c[1] = {6.0};
        double _Complex s[1] = {cset(5.0, 4.0)};

        zlar2v_(&n, x, y, z, &incx, c, s, &incc);

        assert_complex_eq(x[0], 9.0, 1.0, 0.0, "zlar2v_ zero length preserves x");
        assert_complex_eq(y[0], 8.0, 2.0, 0.0, "zlar2v_ zero length preserves y");
        assert_complex_eq(z[0], 7.0, 3.0, 0.0, "zlar2v_ zero length preserves z");
        ASSERT_EQ_DBL(c[0], 6.0, 0.0, "zlar2v_ zero length preserves c");
        assert_complex_eq(s[0], 5.0, 4.0, 0.0, "zlar2v_ zero length preserves s");
    }
}

int main(void) {
    srand(42);
    test_zlar2v_basic();
    print_test_summary("zlar2v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}