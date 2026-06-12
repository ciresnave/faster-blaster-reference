/* Test for slasvc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasvc_(float *d, int *n, float *q, float *u, float *v, float *info_ptr);

static void test_slasvc_basic(void) {
    TEST_SUITE("slasvc_ basic");

    TEST_CASE("negative n reports an argument error through info_ptr");
    {
        float d[1] = {0.0F};
        int n = -1;
        float q[1] = {0.0F};
        float u[1] = {5.0F};
        float v[1] = {6.0F};
        float info = 9.0F;

        slasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_FLT(info, -2.0F, 0.0F, "slasvc_ negative n info");
    }

    TEST_CASE("n=0 quick return resets info and preserves vectors");
    {
        float d[1] = {0.0F};
        int n = 0;
        float q[1] = {0.0F};
        float u[1] = {5.0F};
        float v[1] = {6.0F};
        float info = 9.0F;

        slasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_FLT(info, 0.0F, 0.0F, "slasvc_ n=0 info");
        ASSERT_EQ_FLT(u[0], 5.0F, 0.0F, "slasvc_ n=0 preserves u");
        ASSERT_EQ_FLT(v[0], 6.0F, 0.0F, "slasvc_ n=0 preserves v");
    }

    TEST_CASE("n=1 sets both singular vectors to one");
    {
        float d[1] = {3.0F};
        int n = 1;
        float q[1] = {2.0F};
        float u[1] = {5.0F};
        float v[1] = {6.0F};
        float info = -1.0F;

        slasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_FLT(info, 0.0F, 0.0F, "slasvc_ n=1 info");
        ASSERT_EQ_FLT(u[0], 1.0F, 0.0F, "slasvc_ n=1 sets u[0]");
        ASSERT_EQ_FLT(v[0], 1.0F, 0.0F, "slasvc_ n=1 sets v[0]");
    }

    TEST_CASE("n=2 computes matching normalized left and right vectors");
    {
        float d[2] = {3.0F, 1.0F};
        int n = 2;
        float q[2] = {2.0F, 4.0F};
        float u[2] = {0.0F, 0.0F};
        float v[2] = {0.0F, 0.0F};
        float info = -1.0F;

        slasvc_(d, &n, q, u, v, &info);

        ASSERT_EQ_FLT(info, 0.0F, 0.0F, "slasvc_ n=2 info");
        ASSERT_EQ_FLT(u[0], 0.97014254F, 1.0E-6F, "slasvc_ normalized u[0]");
        ASSERT_EQ_FLT(u[1], -0.24253564F, 1.0E-6F, "slasvc_ normalized u[1]");
        ASSERT_EQ_FLT(v[0], 0.97014254F, 1.0E-6F, "slasvc_ normalized v[0]");
        ASSERT_EQ_FLT(v[1], -0.24253564F, 1.0E-6F, "slasvc_ normalized v[1]");
    }
}

int main(void) {
    srand(42);
    test_slasvc_basic();
    print_test_summary("slasvc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
