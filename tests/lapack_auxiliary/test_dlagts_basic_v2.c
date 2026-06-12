/* Deterministic subset coverage for dlagts_ */
#include "../test_common.h"

extern void dlagts_(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol,
                    int *info);

static void test_dlagts_basic_v2(void) {
    TEST_SUITE("dlagts_ basic v2");

    TEST_CASE("Subset no-pivot solve preserves trailing guard entries");
    {
        int job = 1;
        int n = 4;
        double a[6] = {2.0, 3.0, 4.0, 5.0, 55.0, 56.0};
        double b[5] = {1.0, -2.0, 3.0, 57.0, 58.0};
        double c[5] = {0.25, -0.5, 2.0, 59.0, 60.0};
        double d[4] = {0.5, -1.5, 61.0, 62.0};
        int in[6] = {0, 0, 0, 0, 99, 98};
        double y[6] = {1.5, -10.125, 14.25, 13.0, 77.0, 78.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "dlagts subset no-pivot info");
        ASSERT_EQ_DBL(y[0], 1.0, 1.0e-12, "dlagts subset no-pivot x0");
        ASSERT_EQ_DBL(y[1], -2.0, 1.0e-12, "dlagts subset no-pivot x1");
        ASSERT_EQ_DBL(y[2], 3.0, 1.0e-12, "dlagts subset no-pivot x2");
        ASSERT_EQ_DBL(y[3], -1.0, 1.0e-12, "dlagts subset no-pivot x3");
        ASSERT_EQ_DBL(y[4], 77.0, 1.0e-12, "dlagts subset no-pivot guard0");
        ASSERT_EQ_DBL(y[5], 78.0, 1.0e-12, "dlagts subset no-pivot guard1");
    }

    TEST_CASE("Subset transpose solve preserves trailing guard entries");
    {
        int job = 2;
        int n = 3;
        double a[5] = {2.0, 3.0, 4.0, 55.0, 56.0};
        double b[4] = {1.0, -2.0, 57.0, 58.0};
        double c[4] = {0.25, -0.5, 59.0, 60.0};
        double d[3] = {0.5, 61.0, 62.0};
        int in[5] = {0, 0, 0, 99, 98};
        double y[5] = {3.0, 9.0, -8.25, 77.0, 78.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "dlagts subset transpose info");
        ASSERT_EQ_DBL(y[0], 1.0, 1.0e-12, "dlagts subset transpose x0");
        ASSERT_EQ_DBL(y[1], 2.0, 1.0e-12, "dlagts subset transpose x1");
        ASSERT_EQ_DBL(y[2], -1.0, 1.0e-12, "dlagts subset transpose x2");
        ASSERT_EQ_DBL(y[3], 77.0, 1.0e-12, "dlagts subset transpose guard0");
        ASSERT_EQ_DBL(y[4], 78.0, 1.0e-12, "dlagts subset transpose guard1");
    }

    TEST_CASE("Subset pivot solve uses only the active leading block");
    {
        int job = 1;
        int n = 2;
        double a[4] = {2.0, 4.0, 55.0, 56.0};
        double b[3] = {3.0, 57.0, 58.0};
        double c[3] = {0.5, 59.0, 60.0};
        double d[2] = {0.0, 61.0};
        int in[4] = {1, 0, 99, 98};
        double y[4] = {12.0, 8.0, 77.0, 78.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "dlagts subset pivot info");
        ASSERT_EQ_DBL(y[0], 1.0, 1.0e-12, "dlagts subset pivot x0");
        ASSERT_EQ_DBL(y[1], 2.0, 1.0e-12, "dlagts subset pivot x1");
        ASSERT_EQ_DBL(y[2], 77.0, 1.0e-12, "dlagts subset pivot guard0");
        ASSERT_EQ_DBL(y[3], 78.0, 1.0e-12, "dlagts subset pivot guard1");
    }

    TEST_CASE("Subset negative job perturbs only the active diagonal entry");
    {
        int job = -1;
        int n = 1;
        double a[3] = {0.0, 55.0, 56.0};
        double b[2] = {0.0, 57.0};
        double c[2] = {0.0, 58.0};
        double d[2] = {0.0, 59.0};
        int in[3] = {0, 99, 98};
        double y[3] = {2.0, 77.0, 78.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "dlagts subset perturb info");
        ASSERT_TRUE(tol > 0.0, "dlagts subset perturb updates tol");
        ASSERT_EQ_DBL(y[0], 2.0 / tol, 8.0, "dlagts subset perturb solution");
        ASSERT_EQ_DBL(y[1], 77.0, 1.0e-12, "dlagts subset perturb guard0");
        ASSERT_EQ_DBL(y[2], 78.0, 1.0e-12, "dlagts subset perturb guard1");
    }
}

int main(void) {
    srand(42);
    test_dlagts_basic_v2();
    print_test_summary("dlagts_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
