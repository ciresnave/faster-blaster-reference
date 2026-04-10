/* Tests for zlargv_ */
#include "../test_common.h"

extern void zlargv_(const int *n, double _Complex *x, const int *incx, double _Complex *y, const int *incy, double *c,
                    double _Complex *s, const int *incc);

static void test_zlargv_basic(void) {
    TEST_SUITE("zlargv_ basic");

    TEST_CASE("Quick return leaves buffers unchanged");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double _Complex x[1] = {2.0 + (3.0 * _Complex_I)};
        double _Complex y[1] = {4.0 + (5.0 * _Complex_I)};
        double c[1] = {-1.0};
        double _Complex s[1] = {-2.0 + (-3.0 * _Complex_I)};

        zlargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(creal(x[0]), 2.0, 1.0e-12, "zlargv quick return x real");
        ASSERT_EQ_DBL(cimag(x[0]), 3.0, 1.0e-12, "zlargv quick return x imag");
        ASSERT_EQ_DBL(creal(y[0]), 4.0, 1.0e-12, "zlargv quick return y real");
        ASSERT_EQ_DBL(cimag(y[0]), 5.0, 1.0e-12, "zlargv quick return y imag");
        ASSERT_EQ_DBL(c[0], -1.0, 1.0e-12, "zlargv quick return c");
        ASSERT_EQ_DBL(creal(s[0]), -2.0, 1.0e-12, "zlargv quick return s real");
        ASSERT_EQ_DBL(cimag(s[0]), -3.0, 1.0e-12, "zlargv quick return s imag");
    }

    TEST_CASE("Real-valued complex inputs produce expected rotation");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double _Complex x[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex y[1] = {4.0 + (0.0 * _Complex_I)};
        double c[1] = {0.0};
        double _Complex s[1] = {0.0 + (0.0 * _Complex_I)};

        zlargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "zlargv single r real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlargv single r imag");
        ASSERT_EQ_DBL(creal(y[0]), 4.0, 1.0e-12, "zlargv single keeps y real");
        ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1.0e-12, "zlargv single keeps y imag");
        ASSERT_EQ_DBL(c[0], 0.6, 1.0e-12, "zlargv single c");
        ASSERT_EQ_DBL(creal(s[0]), 0.8, 1.0e-12, "zlargv single s real");
        ASSERT_EQ_DBL(cimag(s[0]), 0.0, 1.0e-12, "zlargv single s imag");
    }

    TEST_CASE("Strided rotations update active elements only");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int incc = 2;
        double _Complex x[4] = {3.0 + (0.0 * _Complex_I), 9.0 + (9.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                8.0 + (8.0 * _Complex_I)};
        double _Complex y[4] = {4.0 + (0.0 * _Complex_I), 7.0 + (7.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                6.0 + (6.0 * _Complex_I)};
        double c[4] = {-1.0, 5.0, -1.0, 4.0};
        double _Complex s[4] = {-1.0 + (0.0 * _Complex_I), 3.0 + (3.0 * _Complex_I), -1.0 + (0.0 * _Complex_I),
                                2.0 + (2.0 * _Complex_I)};

        zlargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "zlargv stride first r real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlargv stride first r imag");
        ASSERT_EQ_DBL(c[0], 0.6, 1.0e-12, "zlargv stride first c");
        ASSERT_EQ_DBL(creal(s[0]), 0.8, 1.0e-12, "zlargv stride first s real");
        ASSERT_EQ_DBL(cimag(s[0]), 0.0, 1.0e-12, "zlargv stride first s imag");
        ASSERT_EQ_DBL(creal(x[2]), 2.0, 1.0e-12, "zlargv stride second r real");
        ASSERT_EQ_DBL(cimag(x[2]), 0.0, 1.0e-12, "zlargv stride second r imag");
        ASSERT_EQ_DBL(c[2], 0.0, 1.0e-12, "zlargv stride second c");
        ASSERT_EQ_DBL(creal(s[2]), 1.0, 1.0e-12, "zlargv stride second s real");
        ASSERT_EQ_DBL(cimag(s[2]), 0.0, 1.0e-12, "zlargv stride second s imag");
        ASSERT_EQ_DBL(creal(x[1]), 9.0, 1.0e-12, "zlargv stride x padding real");
        ASSERT_EQ_DBL(cimag(x[1]), 9.0, 1.0e-12, "zlargv stride x padding imag");
        ASSERT_EQ_DBL(c[1], 5.0, 1.0e-12, "zlargv stride c padding");
    }
}

int main(void) {
    srand(42);
    test_zlargv_basic();
    print_test_summary("zlargv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
