/* Test for dlasvc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasvc_(double *d, int *n, double *q, double *u, double *v, double *info_ptr);

static void test_dlasvc_basic(void) {
    TEST_SUITE("dlasvc_ basic");

    TEST_CASE("negative n reports an argument error through info_ptr");
    {
        double d[1] = {0.0};
        int n = -1;
        double q[1] = {0.0};
        double u[1] = {5.0};
        double v[1] = {6.0};
        double info = 9.0;

        dlasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_DBL(info, -2.0, 0.0, "dlasvc_ negative n info");
    }

    TEST_CASE("n=0 quick return resets info and preserves vectors");
    {
        double d[1] = {0.0};
        int n = 0;
        double q[1] = {0.0};
        double u[1] = {5.0};
        double v[1] = {6.0};
        double info = 9.0;

        dlasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_DBL(info, 0.0, 0.0, "dlasvc_ n=0 info");
        ASSERT_EQ_DBL(u[0], 5.0, 0.0, "dlasvc_ n=0 preserves u");
        ASSERT_EQ_DBL(v[0], 6.0, 0.0, "dlasvc_ n=0 preserves v");
    }

    TEST_CASE("n=1 sets both singular vectors to one");
    {
        double d[1] = {3.0};
        int n = 1;
        double q[1] = {2.0};
        double u[1] = {5.0};
        double v[1] = {6.0};
        double info = -1.0;

        dlasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_DBL(info, 0.0, 0.0, "dlasvc_ n=1 info");
        ASSERT_EQ_DBL(u[0], 1.0, 0.0, "dlasvc_ n=1 sets u[0]");
        ASSERT_EQ_DBL(v[0], 1.0, 0.0, "dlasvc_ n=1 sets v[0]");
    }

    TEST_CASE("n=2 computes matching normalized left and right vectors");
    {
        double d[2] = {3.0, 1.0};
        int n = 2;
        double q[2] = {2.0, 4.0};
        double u[2] = {0.0, 0.0};
        double v[2] = {0.0, 0.0};
        double info = -1.0;

        dlasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_DBL(info, 0.0, 0.0, "dlasvc_ n=2 info");
        ASSERT_EQ_DBL(u[0], 0.9701425001453319, 1.0E-12, "dlasvc_ normalized u[0]");
        ASSERT_EQ_DBL(u[1], -0.24253562503633297, 1.0E-12, "dlasvc_ normalized u[1]");
        ASSERT_EQ_DBL(v[0], 0.9701425001453319, 1.0E-12, "dlasvc_ normalized v[0]");
        ASSERT_EQ_DBL(v[1], -0.24253562503633297, 1.0E-12, "dlasvc_ normalized v[1]");
    }
}

int main(void) {
    srand(42);
    test_dlasvc_basic();
    print_test_summary("dlasvc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
