/* Deterministic tests for dlagts_ */
#include "../test_common.h"
#include <math.h>

extern void dlagts_(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol,
                    int *info);

static void test_dlagts_basic(void) {
    TEST_SUITE("dlagts_ basic");

    TEST_CASE("Quick return leaves an empty system unchanged");
    {
        int job = 1;
        int n = 0;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double c[1] = {0.0};
        double d[1] = {0.0};
        int in[1] = {0};
        double y[1] = {7.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_DBL(y[0], 7.0, 0.0, "quick return rhs");
    }

    TEST_CASE("Solves a no-pivot factored tridiagonal system with a second superdiagonal");
    {
        int job = 1;
        int n = 4;
        double a[4] = {2.0, 3.0, 4.0, 5.0};
        double b[3] = {1.0, -2.0, 3.0};
        double c[3] = {0.25, -0.5, 2.0};
        double d[2] = {0.5, -1.5};
        int in[4] = {0, 0, 0, 0};
        double y[4] = {1.5, -10.125, 14.25, 13.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "no-pivot info");
        ASSERT_EQ_DBL(y[0], 1.0, 1.0e-12, "no-pivot x0");
        ASSERT_EQ_DBL(y[1], -2.0, 1.0e-12, "no-pivot x1");
        ASSERT_EQ_DBL(y[2], 3.0, 1.0e-12, "no-pivot x2");
        ASSERT_EQ_DBL(y[3], -1.0, 1.0e-12, "no-pivot x3");
    }

    TEST_CASE("Honors pivot metadata produced by dlagtf");
    {
        int job = 1;
        int n = 2;
        double a[2] = {2.0, 4.0};
        double b[1] = {3.0};
        double c[1] = {0.5};
        double d[1] = {0.0};
        int in[2] = {1, 0};
        double y[2] = {12.0, 8.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "pivot info");
        ASSERT_EQ_DBL(y[0], 1.0, 1.0e-12, "pivot x0");
        ASSERT_EQ_DBL(y[1], 2.0, 1.0e-12, "pivot x1");
    }

    TEST_CASE("Reports overflow risk when positive JOB sees a zero diagonal");
    {
        int job = 1;
        int n = 1;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double c[1] = {0.0};
        double d[1] = {0.0};
        int in[1] = {0};
        double y[1] = {1.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 1, "positive job overflow info");
    }

    TEST_CASE("Negative JOB perturbs a zero diagonal and computes a solution");
    {
        int job = -1;
        int n = 1;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double c[1] = {0.0};
        double d[1] = {0.0};
        int in[1] = {0};
        double y[1] = {2.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "perturbation info");
        ASSERT_TRUE(tol > 0.0, "perturbation updates tol");
        ASSERT_EQ_DBL(y[0], 2.0 / tol, 8.0, "perturbed solution");
    }
}

int main(void) {
    srand(42);
    test_dlagts_basic();
    print_test_summary("dlagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
