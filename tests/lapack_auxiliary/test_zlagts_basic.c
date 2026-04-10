/* Deterministic tests for zlagts_ */
#include "../test_common.h"
#include <math.h>

extern void zlagts_(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *d,
                    int *in, double _Complex *y, double _Complex *tol, int *info);

static void test_zlagts_basic(void) {
    TEST_SUITE("zlagts_ basic");

    TEST_CASE("Quick return leaves an empty system unchanged");
    {
        int job = 1;
        int n = 0;
        double _Complex a[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex b[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex c[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex d[1] = {(0.0 + (0.0 * _Complex_I))};
        int in[1] = {0};
        double _Complex y[1] = {(7.0 - (3.0 * _Complex_I))};
        double _Complex tol = (0.0 + (0.0 * _Complex_I));
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_DBL(creal(y[0]), 7.0, 0.0, "quick return real");
        ASSERT_EQ_DBL(cimag(y[0]), -3.0, 0.0, "quick return imag");
    }

    TEST_CASE("Solves a no-pivot factored system with complex right-hand sides");
    {
        int job = 1;
        int n = 3;
        double _Complex a[3] = {(2.0 + (0.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)), (4.0 + (0.0 * _Complex_I))};
        double _Complex b[2] = {(1.0 + (0.0 * _Complex_I)), (-2.0 + (0.0 * _Complex_I))};
        double _Complex c[2] = {(0.25 + (0.0 * _Complex_I)), (-0.5 + (0.0 * _Complex_I))};
        double _Complex d[1] = {(0.5 + (0.0 * _Complex_I))};
        int in[3] = {0, 0, 0};
        double _Complex y[3] = {(1.25 + (4.75 * _Complex_I)), (-3.6875 + (5.1875 * _Complex_I)),
                                (4.0 - (4.0 * _Complex_I))};
        double _Complex tol = (0.0 + (0.0 * _Complex_I));
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "no-pivot info");
        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "no-pivot x0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "no-pivot x0 imag");
        ASSERT_EQ_DBL(creal(y[1]), -1.0, 1.0e-12, "no-pivot x1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 1.0, 1.0e-12, "no-pivot x1 imag");
        ASSERT_EQ_DBL(creal(y[2]), 0.5, 1.0e-12, "no-pivot x2 real");
        ASSERT_EQ_DBL(cimag(y[2]), -0.5, 1.0e-12, "no-pivot x2 imag");
    }

    TEST_CASE("Solves the transpose system for complex data");
    {
        int job = 2;
        int n = 3;
        double _Complex a[3] = {(2.0 + (0.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)), (4.0 + (0.0 * _Complex_I))};
        double _Complex b[2] = {(1.0 + (0.0 * _Complex_I)), (-2.0 + (0.0 * _Complex_I))};
        double _Complex c[2] = {(0.25 + (0.0 * _Complex_I)), (-0.5 + (0.0 * _Complex_I))};
        double _Complex d[1] = {(0.5 + (0.0 * _Complex_I))};
        int in[3] = {0, 0, 0};
        double _Complex y[3] = {(3.0 - (1.75 * _Complex_I)), (9.0 - (3.875 * _Complex_I)),
                                (-8.25 + (13.5625 * _Complex_I))};
        double _Complex tol = (0.0 + (0.0 * _Complex_I));
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "transpose info");
        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "transpose x0 real");
        ASSERT_EQ_DBL(cimag(y[0]), -1.0, 1.0e-12, "transpose x0 imag");
        ASSERT_EQ_DBL(creal(y[1]), 2.0, 1.0e-12, "transpose x1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 0.5, 1.0e-12, "transpose x1 imag");
        ASSERT_EQ_DBL(creal(y[2]), -1.0, 1.0e-12, "transpose x2 real");
        ASSERT_EQ_DBL(cimag(y[2]), 3.0, 1.0e-12, "transpose x2 imag");
    }

    TEST_CASE("Honors pivot metadata for complex solves");
    {
        int job = 1;
        int n = 2;
        double _Complex a[2] = {(2.0 + (0.0 * _Complex_I)), (4.0 + (0.0 * _Complex_I))};
        double _Complex b[1] = {(3.0 + (0.0 * _Complex_I))};
        double _Complex c[1] = {(0.5 + (0.0 * _Complex_I))};
        double _Complex d[1] = {(0.0 + (0.0 * _Complex_I))};
        int in[2] = {1, 0};
        double _Complex y[2] = {(-4.5 + (4.75 * _Complex_I)), (-1.0 + (5.5 * _Complex_I))};
        double _Complex tol = (0.0 + (0.0 * _Complex_I));
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "pivot info");
        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "pivot x0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "pivot x0 imag");
        ASSERT_EQ_DBL(creal(y[1]), -1.0, 1.0e-12, "pivot x1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 0.5, 1.0e-12, "pivot x1 imag");
    }

    TEST_CASE("Negative JOB perturbs a zero diagonal for inverse iteration use cases");
    {
        int job = -1;
        int n = 1;
        double _Complex a[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex b[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex c[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex d[1] = {(0.0 + (0.0 * _Complex_I))};
        int in[1] = {0};
        double _Complex y[1] = {(2.0 - (4.0 * _Complex_I))};
        double _Complex tol = (0.0 + (0.0 * _Complex_I));
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "perturbation info");
        ASSERT_TRUE(creal(tol) > 0.0, "perturbation updates tol");
        ASSERT_EQ_DBL(cimag(tol), 0.0, 1.0e-18, "perturbation tol imag");
        ASSERT_EQ_DBL(creal(y[0]), 2.0 / creal(tol), 32.0, "perturbed real");
        ASSERT_EQ_DBL(cimag(y[0]), -4.0 / creal(tol), 32.0, "perturbed imag");
    }
}

int main(void) {
    srand(42);
    test_zlagts_basic();
    print_test_summary("zlagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
