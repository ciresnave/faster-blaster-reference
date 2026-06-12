/* Test for slasv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv_(int *n, float *d, float *e, float *u, int *ldu, float *v, int *ldv, float *cs, float *sn, int *info);

static void test_slasv_basic(void) {
    TEST_SUITE("slasv_ basic");

    TEST_CASE("negative n reports an argument error");
    {
        int n = -1;
        int ldu = 1;
        int ldv = 1;
        int info = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float cs[1] = {0.0F};
        float sn[1] = {0.0F};

        slasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);

        ASSERT_EQ_INT(-1, info, "slasv_ negative n info");
    }

    TEST_CASE("short leading dimensions report argument errors");
    {
        int n = 2;
        int ldu = 1;
        int ldv = 2;
        int info = 0;
        float d[2] = {0.0F, 0.0F};
        float e[2] = {0.0F, 0.0F};
        float u[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float v[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float cs[2] = {0.0F, 0.0F};
        float sn[2] = {0.0F, 0.0F};

        slasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);
        ASSERT_EQ_INT(-5, info, "slasv_ short ldu info");

        ldu = 2;
        ldv = 1;
        info = 0;
        slasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);
        ASSERT_EQ_INT(-7, info, "slasv_ short ldv info");
    }

    TEST_CASE("n=0 quick return preserves buffers");
    {
        int n = 0;
        int ldu = 1;
        int ldv = 1;
        int info = -1;
        float d[1] = {3.0F};
        float e[1] = {4.0F};
        float u[1] = {5.0F};
        float v[1] = {6.0F};
        float cs[1] = {7.0F};
        float sn[1] = {8.0F};

        slasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);

        ASSERT_EQ_INT(0, info, "slasv_ n=0 info");
        ASSERT_EQ_FLT(u[0], 5.0F, 0.0F, "slasv_ n=0 preserves U");
        ASSERT_EQ_FLT(v[0], 6.0F, 0.0F, "slasv_ n=0 preserves V");
        ASSERT_EQ_FLT(cs[0], 7.0F, 0.0F, "slasv_ n=0 preserves cs");
        ASSERT_EQ_FLT(sn[0], 8.0F, 0.0F, "slasv_ n=0 preserves sn");
    }

    TEST_CASE("valid n=2 call initializes diagonal identities and rotation scalars");
    {
        int n = 2;
        int ldu = 2;
        int ldv = 2;
        int info = -1;
        float d[2] = {9.0F, 8.0F};
        float e[2] = {7.0F, 6.0F};
        float u[4] = {11.0F, 12.0F, 13.0F, 14.0F};
        float v[4] = {21.0F, 22.0F, 23.0F, 24.0F};
        float cs[2] = {31.0F, 32.0F};
        float sn[2] = {41.0F, 42.0F};

        slasv_(&n, d, e, u, &ldu, v, &ldv, cs, sn, &info);

        ASSERT_EQ_INT(0, info, "slasv_ valid call info");
        ASSERT_EQ_FLT(u[0], 1.0F, 0.0F, "slasv_ sets U(0,0)");
        ASSERT_EQ_FLT(u[1], 12.0F, 0.0F, "slasv_ preserves U(1,0)");
        ASSERT_EQ_FLT(u[2], 13.0F, 0.0F, "slasv_ preserves U(0,1)");
        ASSERT_EQ_FLT(u[3], 1.0F, 0.0F, "slasv_ sets U(1,1)");
        ASSERT_EQ_FLT(v[0], 1.0F, 0.0F, "slasv_ sets V(0,0)");
        ASSERT_EQ_FLT(v[1], 22.0F, 0.0F, "slasv_ preserves V(1,0)");
        ASSERT_EQ_FLT(v[2], 23.0F, 0.0F, "slasv_ preserves V(0,1)");
        ASSERT_EQ_FLT(v[3], 1.0F, 0.0F, "slasv_ sets V(1,1)");
        ASSERT_EQ_FLT(cs[0], 1.0F, 0.0F, "slasv_ sets cs[0]");
        ASSERT_EQ_FLT(cs[1], 1.0F, 0.0F, "slasv_ sets cs[1]");
        ASSERT_EQ_FLT(sn[0], 0.0F, 0.0F, "slasv_ sets sn[0]");
        ASSERT_EQ_FLT(sn[1], 42.0F, 0.0F, "slasv_ preserves sn tail");
    }
}

int main(void) {
    srand(42);
    test_slasv_basic();
    print_test_summary("slasv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
