/* Tests for slarft_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarft_(const char *direct, const char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t, int *ldt, int *info);

static void test_slarft_basic(void) {
    TEST_SUITE("slarft_ basic");

    TEST_CASE("Negative n reports info");
    {
        char direct = 'F';
        char storev = 'C';
        int n = -1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        float v[1] = {1.0F};
        float tau[1] = {2.0F};
        float t[1] = {0.0F};
        int info = 0;

        slarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(-3, info, "slarft negative n info");
    }

    TEST_CASE("k=1 copies tau to T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        float v[3] = {1.0F, 2.0F, 3.0F};
        float tau[1] = {1.25F};
        float t[1] = {0.0F};
        int info = -1;

        slarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "slarft basic info");
        ASSERT_EQ_FLT(t[0], 1.25F, 1.0e-6F, "slarft basic diagonal");
    }

    TEST_CASE("Zero tau yields zero T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        float v[3] = {1.0F, 2.0F, 3.0F};
        float tau[1] = {0.0F};
        float t[1] = {9.0F};
        int info = -1;

        slarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "slarft zero tau info");
        ASSERT_EQ_FLT(t[0], 0.0F, 1.0e-6F, "slarft zero tau diagonal");
    }

    TEST_CASE("Orthogonal reflectors stay diagonal");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 2;
        int ldv = 3;
        int ldt = 2;
        float v[6] = {1.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float tau[2] = {2.0F, 3.0F};
        float t[4] = {-1.0F, -1.0F, -1.0F, -1.0F};
        int info = -1;

        slarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "slarft orthogonal info");
        ASSERT_EQ_FLT(t[0], 2.0F, 1.0e-6F, "slarft orthogonal t00");
        ASSERT_EQ_FLT(t[1], 0.0F, 1.0e-6F, "slarft orthogonal t10");
        ASSERT_EQ_FLT(t[2], 0.0F, 1.0e-6F, "slarft orthogonal t01");
        ASSERT_EQ_FLT(t[3], 3.0F, 1.0e-6F, "slarft orthogonal t11");
    }

    TEST_CASE("Backward rowwise k=1 copies tau");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 3;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        float v[3] = {1.0F, -2.0F, 3.0F};
        float tau[1] = {0.75F};
        float t[1] = {0.0F};
        int info = -1;

        slarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "slarft backward rowwise info");
        ASSERT_EQ_FLT(t[0], 0.75F, 1.0e-6F, "slarft backward rowwise diagonal");
    }
}

int main(void) {
    srand(42);
    test_slarft_basic();
    print_test_summary("slarft_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
