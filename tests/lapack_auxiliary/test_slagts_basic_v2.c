/* Deterministic subset coverage for slagts_ */
#include "../test_common.h"

extern void slagts_(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol, int *info);

static void test_slagts_basic_v2(void) {
    TEST_SUITE("slagts_ basic v2");

    TEST_CASE("Subset no-pivot solve preserves trailing guard entries");
    {
        int job = 1;
        int n = 4;
        float a[6] = {2.0F, 3.0F, 4.0F, 5.0F, 55.0F, 56.0F};
        float b[5] = {1.0F, -2.0F, 3.0F, 57.0F, 58.0F};
        float c[5] = {0.25F, -0.5F, 2.0F, 59.0F, 60.0F};
        float d[4] = {0.5F, -1.5F, 61.0F, 62.0F};
        int in[6] = {0, 0, 0, 0, 99, 98};
        float y[6] = {1.5F, -10.125F, 14.25F, 13.0F, 77.0F, 78.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "slagts subset no-pivot info");
        ASSERT_EQ_FLT(y[0], 1.0F, 1.0e-5F, "slagts subset no-pivot x0");
        ASSERT_EQ_FLT(y[1], -2.0F, 1.0e-5F, "slagts subset no-pivot x1");
        ASSERT_EQ_FLT(y[2], 3.0F, 1.0e-5F, "slagts subset no-pivot x2");
        ASSERT_EQ_FLT(y[3], -1.0F, 1.0e-5F, "slagts subset no-pivot x3");
        ASSERT_EQ_FLT(y[4], 77.0F, 1.0e-6F, "slagts subset no-pivot guard0");
        ASSERT_EQ_FLT(y[5], 78.0F, 1.0e-6F, "slagts subset no-pivot guard1");
    }

    TEST_CASE("Subset transpose solve preserves trailing guard entries");
    {
        int job = 2;
        int n = 3;
        float a[5] = {2.0F, 3.0F, 4.0F, 55.0F, 56.0F};
        float b[4] = {1.0F, -2.0F, 57.0F, 58.0F};
        float c[4] = {0.25F, -0.5F, 59.0F, 60.0F};
        float d[3] = {0.5F, 61.0F, 62.0F};
        int in[5] = {0, 0, 0, 99, 98};
        float y[5] = {3.0F, 9.0F, -8.25F, 77.0F, 78.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "slagts subset transpose info");
        ASSERT_EQ_FLT(y[0], 1.0F, 1.0e-5F, "slagts subset transpose x0");
        ASSERT_EQ_FLT(y[1], 2.0F, 1.0e-5F, "slagts subset transpose x1");
        ASSERT_EQ_FLT(y[2], -1.0F, 1.0e-5F, "slagts subset transpose x2");
        ASSERT_EQ_FLT(y[3], 77.0F, 1.0e-6F, "slagts subset transpose guard0");
        ASSERT_EQ_FLT(y[4], 78.0F, 1.0e-6F, "slagts subset transpose guard1");
    }

    TEST_CASE("Subset pivot solve uses only the active leading block");
    {
        int job = 1;
        int n = 2;
        float a[4] = {2.0F, 4.0F, 55.0F, 56.0F};
        float b[3] = {3.0F, 57.0F, 58.0F};
        float c[3] = {0.5F, 59.0F, 60.0F};
        float d[2] = {0.0F, 61.0F};
        int in[4] = {1, 0, 99, 98};
        float y[4] = {12.0F, 8.0F, 77.0F, 78.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "slagts subset pivot info");
        ASSERT_EQ_FLT(y[0], 1.0F, 1.0e-6F, "slagts subset pivot x0");
        ASSERT_EQ_FLT(y[1], 2.0F, 1.0e-6F, "slagts subset pivot x1");
        ASSERT_EQ_FLT(y[2], 77.0F, 1.0e-6F, "slagts subset pivot guard0");
        ASSERT_EQ_FLT(y[3], 78.0F, 1.0e-6F, "slagts subset pivot guard1");
    }

    TEST_CASE("Subset negative job perturbs only the active diagonal entry");
    {
        int job = -1;
        int n = 1;
        float a[3] = {0.0F, 55.0F, 56.0F};
        float b[2] = {0.0F, 57.0F};
        float c[2] = {0.0F, 58.0F};
        float d[2] = {0.0F, 59.0F};
        int in[3] = {0, 99, 98};
        float y[3] = {2.0F, 77.0F, 78.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "slagts subset perturb info");
        ASSERT_TRUE(tol > 0.0F, "slagts subset perturb updates tol");
        ASSERT_EQ_FLT(y[0], 2.0F / tol, 4.0F, "slagts subset perturb solution");
        ASSERT_EQ_FLT(y[1], 77.0F, 1.0e-6F, "slagts subset perturb guard0");
        ASSERT_EQ_FLT(y[2], 78.0F, 1.0e-6F, "slagts subset perturb guard1");
    }
}

int main(void) {
    srand(42);
    test_slagts_basic_v2();
    print_test_summary("slagts_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
