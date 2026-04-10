/* Deterministic tests for slagts_ */
#include "../test_common.h"
#include <math.h>

extern void slagts_(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol, int *info);

static void test_slagts_basic(void) {
    TEST_SUITE("slagts_ basic");

    TEST_CASE("Quick return leaves an empty system unchanged");
    {
        int job = 1;
        int n = 0;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float c[1] = {0.0F};
        float d[1] = {0.0F};
        int in[1] = {0};
        float y[1] = {7.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_FLT(y[0], 7.0F, 0.0F, "quick return rhs");
    }

    TEST_CASE("Solves a no-pivot factored tridiagonal system with a second superdiagonal");
    {
        int job = 1;
        int n = 4;
        float a[4] = {2.0F, 3.0F, 4.0F, 5.0F};
        float b[3] = {1.0F, -2.0F, 3.0F};
        float c[3] = {0.25F, -0.5F, 2.0F};
        float d[2] = {0.5F, -1.5F};
        int in[4] = {0, 0, 0, 0};
        float y[4] = {1.5F, -10.125F, 14.25F, 13.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "no-pivot info");
        ASSERT_EQ_FLT(y[0], 1.0F, 1.0e-5F, "no-pivot x0");
        ASSERT_EQ_FLT(y[1], -2.0F, 1.0e-5F, "no-pivot x1");
        ASSERT_EQ_FLT(y[2], 3.0F, 1.0e-5F, "no-pivot x2");
        ASSERT_EQ_FLT(y[3], -1.0F, 1.0e-5F, "no-pivot x3");
    }

    TEST_CASE("Honors pivot metadata produced by slagtf");
    {
        int job = 1;
        int n = 2;
        float a[2] = {2.0F, 4.0F};
        float b[1] = {3.0F};
        float c[1] = {0.5F};
        float d[1] = {0.0F};
        int in[2] = {1, 0};
        float y[2] = {12.0F, 8.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "pivot info");
        ASSERT_EQ_FLT(y[0], 1.0F, 1.0e-6F, "pivot x0");
        ASSERT_EQ_FLT(y[1], 2.0F, 1.0e-6F, "pivot x1");
    }

    TEST_CASE("Reports overflow risk when positive JOB sees a zero diagonal");
    {
        int job = 1;
        int n = 1;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float c[1] = {0.0F};
        float d[1] = {0.0F};
        int in[1] = {0};
        float y[1] = {1.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 1, "positive job overflow info");
    }

    TEST_CASE("Negative JOB perturbs a zero diagonal and computes a solution");
    {
        int job = -1;
        int n = 1;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float c[1] = {0.0F};
        float d[1] = {0.0F};
        int in[1] = {0};
        float y[1] = {2.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "perturbation info");
        ASSERT_TRUE(tol > 0.0F, "perturbation updates tol");
        ASSERT_EQ_FLT(y[0], 2.0F / tol, 4.0F, "perturbed solution");
    }
}

int main(void) {
    srand(42);
    test_slagts_basic();
    print_test_summary("slagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
