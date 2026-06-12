/* Test for dlasv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasv_(int *n, double *d, double *e, double *u, int *ldu, double *v, int *ldv, double *cs, double *sn, int *info);

static void test_dlasv_basic(void) {
    TEST_SUITE("dlasv_ basic");

    TEST_CASE("negative n reports an argument error");
    {
        int n = -1;
        int ldu = 1;
        int ldv = 1;
        int info = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double cs[1] = {0.0};
        double sn[1] = {0.0};

        dlasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);

        ASSERT_EQ_INT(-1, info, "dlasv_ negative n info");
    }

    TEST_CASE("short leading dimensions report argument errors");
    {
        int n = 2;
        int ldu = 1;
        int ldv = 2;
        int info = 0;
        double d[2] = {0.0, 0.0};
        double e[2] = {0.0, 0.0};
        double u[4] = {0.0, 0.0, 0.0, 0.0};
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double cs[2] = {0.0, 0.0};
        double sn[2] = {0.0, 0.0};

        dlasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);
        ASSERT_EQ_INT(-5, info, "dlasv_ short ldu info");

        ldu = 2;
        ldv = 1;
        info = 0;
        dlasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);
        ASSERT_EQ_INT(-7, info, "dlasv_ short ldv info");
    }

    TEST_CASE("n=0 quick return preserves buffers");
    {
        int n = 0;
        int ldu = 1;
        int ldv = 1;
        int info = -1;
        double d[1] = {3.0};
        double e[1] = {4.0};
        double u[1] = {5.0};
        double v[1] = {6.0};
        double cs[1] = {7.0};
        double sn[1] = {8.0};

        dlasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);

        ASSERT_EQ_INT(0, info, "dlasv_ n=0 info");
        ASSERT_EQ_DBL(u[0], 5.0, 0.0, "dlasv_ n=0 preserves U");
        ASSERT_EQ_DBL(v[0], 6.0, 0.0, "dlasv_ n=0 preserves V");
        ASSERT_EQ_DBL(cs[0], 7.0, 0.0, "dlasv_ n=0 preserves cs");
        ASSERT_EQ_DBL(sn[0], 8.0, 0.0, "dlasv_ n=0 preserves sn");
    }

    TEST_CASE("valid n=2 call initializes diagonal identities and rotation scalars");
    {
        int n = 2;
        int ldu = 2;
        int ldv = 2;
        int info = -1;
        double d[2] = {9.0, 8.0};
        double e[2] = {7.0, 6.0};
        double u[4] = {11.0, 12.0, 13.0, 14.0};
        double v[4] = {21.0, 22.0, 23.0, 24.0};
        double cs[2] = {31.0, 32.0};
        double sn[2] = {41.0, 42.0};

        dlasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);

        ASSERT_EQ_INT(0, info, "dlasv_ valid call info");
        ASSERT_EQ_DBL(u[0], 1.0, 0.0, "dlasv_ sets U(0,0)");
        ASSERT_EQ_DBL(u[1], 12.0, 0.0, "dlasv_ preserves U(1,0)");
        ASSERT_EQ_DBL(u[2], 13.0, 0.0, "dlasv_ preserves U(0,1)");
        ASSERT_EQ_DBL(u[3], 1.0, 0.0, "dlasv_ sets U(1,1)");
        ASSERT_EQ_DBL(v[0], 1.0, 0.0, "dlasv_ sets V(0,0)");
        ASSERT_EQ_DBL(v[1], 22.0, 0.0, "dlasv_ preserves V(1,0)");
        ASSERT_EQ_DBL(v[2], 23.0, 0.0, "dlasv_ preserves V(0,1)");
        ASSERT_EQ_DBL(v[3], 1.0, 0.0, "dlasv_ sets V(1,1)");
        ASSERT_EQ_DBL(cs[0], 1.0, 0.0, "dlasv_ sets cs[0]");
        ASSERT_EQ_DBL(cs[1], 1.0, 0.0, "dlasv_ sets cs[1]");
        ASSERT_EQ_DBL(sn[0], 0.0, 0.0, "dlasv_ sets sn[0]");
        ASSERT_EQ_DBL(sn[1], 42.0, 0.0, "dlasv_ preserves sn tail");
    }
}

int main(void) {
    srand(42);
    test_dlasv_basic();
    print_test_summary("dlasv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
