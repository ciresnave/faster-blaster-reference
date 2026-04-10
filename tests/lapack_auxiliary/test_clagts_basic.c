/* Deterministic tests for clagts_ */
#include "../test_common.h"
#include <math.h>

extern void clagts_(int *job, int *n, float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *d,
                    int *in, float _Complex *y, float _Complex *tol, int *info);

static void test_clagts_basic(void) {
    TEST_SUITE("clagts_ basic");

    TEST_CASE("Quick return leaves an empty system unchanged");
    {
        int job = 1;
        int n = 0;
        float _Complex a[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex b[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex c[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex d[1] = {(0.0F + (0.0F * _Complex_I))};
        int in[1] = {0};
        float _Complex y[1] = {(7.0F - (3.0F * _Complex_I))};
        float _Complex tol = (0.0F + (0.0F * _Complex_I));
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_FLT(crealf(y[0]), 7.0F, 0.0F, "quick return real");
        ASSERT_EQ_FLT(cimagf(y[0]), -3.0F, 0.0F, "quick return imag");
    }

    TEST_CASE("Solves a no-pivot factored system with complex right-hand sides");
    {
        int job = 1;
        int n = 3;
        float _Complex a[3] = {(2.0F + (0.0F * _Complex_I)), (3.0F + (0.0F * _Complex_I)),
                               (4.0F + (0.0F * _Complex_I))};
        float _Complex b[2] = {(1.0F + (0.0F * _Complex_I)), (-2.0F + (0.0F * _Complex_I))};
        float _Complex c[2] = {(0.25F + (0.0F * _Complex_I)), (-0.5F + (0.0F * _Complex_I))};
        float _Complex d[1] = {(0.5F + (0.0F * _Complex_I))};
        int in[3] = {0, 0, 0};
        float _Complex y[3] = {(1.25F + (4.75F * _Complex_I)), (-3.6875F + (5.1875F * _Complex_I)),
                               (4.0F - (4.0F * _Complex_I))};
        float _Complex tol = (0.0F + (0.0F * _Complex_I));
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "no-pivot info");
        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "no-pivot x0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "no-pivot x0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), -1.0F, 1.0e-5F, "no-pivot x1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 1.0F, 1.0e-5F, "no-pivot x1 imag");
        ASSERT_EQ_FLT(crealf(y[2]), 0.5F, 1.0e-5F, "no-pivot x2 real");
        ASSERT_EQ_FLT(cimagf(y[2]), -0.5F, 1.0e-5F, "no-pivot x2 imag");
    }

    TEST_CASE("Solves the transpose system for complex data");
    {
        int job = 2;
        int n = 3;
        float _Complex a[3] = {(2.0F + (0.0F * _Complex_I)), (3.0F + (0.0F * _Complex_I)),
                               (4.0F + (0.0F * _Complex_I))};
        float _Complex b[2] = {(1.0F + (0.0F * _Complex_I)), (-2.0F + (0.0F * _Complex_I))};
        float _Complex c[2] = {(0.25F + (0.0F * _Complex_I)), (-0.5F + (0.0F * _Complex_I))};
        float _Complex d[1] = {(0.5F + (0.0F * _Complex_I))};
        int in[3] = {0, 0, 0};
        float _Complex y[3] = {(3.0F - (1.75F * _Complex_I)), (9.0F - (3.875F * _Complex_I)),
                               (-8.25F + (13.5625F * _Complex_I))};
        float _Complex tol = (0.0F + (0.0F * _Complex_I));
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "transpose info");
        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "transpose x0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), -1.0F, 1.0e-5F, "transpose x0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 2.0F, 1.0e-5F, "transpose x1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 0.5F, 1.0e-5F, "transpose x1 imag");
        ASSERT_EQ_FLT(crealf(y[2]), -1.0F, 1.0e-5F, "transpose x2 real");
        ASSERT_EQ_FLT(cimagf(y[2]), 3.0F, 1.0e-5F, "transpose x2 imag");
    }

    TEST_CASE("Honors pivot metadata for complex solves");
    {
        int job = 1;
        int n = 2;
        float _Complex a[2] = {(2.0F + (0.0F * _Complex_I)), (4.0F + (0.0F * _Complex_I))};
        float _Complex b[1] = {(3.0F + (0.0F * _Complex_I))};
        float _Complex c[1] = {(0.5F + (0.0F * _Complex_I))};
        float _Complex d[1] = {(0.0F + (0.0F * _Complex_I))};
        int in[2] = {1, 0};
        float _Complex y[2] = {(-4.5F + (4.75F * _Complex_I)), (-1.0F + (5.5F * _Complex_I))};
        float _Complex tol = (0.0F + (0.0F * _Complex_I));
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "pivot info");
        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "pivot x0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "pivot x0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), -1.0F, 1.0e-5F, "pivot x1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 0.5F, 1.0e-5F, "pivot x1 imag");
    }

    TEST_CASE("Negative JOB perturbs a zero diagonal for inverse iteration use cases");
    {
        int job = -1;
        int n = 1;
        float _Complex a[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex b[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex c[1] = {(0.0F + (0.0F * _Complex_I))};
        float _Complex d[1] = {(0.0F + (0.0F * _Complex_I))};
        int in[1] = {0};
        float _Complex y[1] = {(2.0F - (4.0F * _Complex_I))};
        float _Complex tol = (0.0F + (0.0F * _Complex_I));
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "perturbation info");
        ASSERT_TRUE(crealf(tol) > 0.0F, "perturbation updates tol");
        ASSERT_EQ_FLT(cimagf(tol), 0.0F, 1.0e-7F, "perturbation tol imag");
        ASSERT_EQ_FLT(crealf(y[0]), 2.0F / crealf(tol), 16.0F, "perturbed real");
        ASSERT_EQ_FLT(cimagf(y[0]), -4.0F / crealf(tol), 16.0F, "perturbed imag");
    }
}

int main(void) {
    srand(42);
    test_clagts_basic();
    print_test_summary("clagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
