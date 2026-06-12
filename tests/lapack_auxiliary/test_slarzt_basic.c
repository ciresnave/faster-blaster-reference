/* Tests for slarzt_ */
#include "../test_common.h"

extern void slarzt_(char *direct, char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t, int *ldt);

static void test_slarzt_forms_lower_triangular_factor(void) {
    TEST_SUITE("slarzt_ basic");
    TEST_CASE("Forms the backward rowwise triangular factor");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 3;
        int k = 3;
        int ldv = 3;
        int ldt = 3;
        float v[9] = {1.0F, 0.0F, 4.0F, 2.0F, 1.0F, 0.0F, 0.0F, 3.0F, 1.0F};
        float tau[3] = {2.0F, -1.0F, 0.5F};
        float t[9] = {9.0F, 9.0F, 9.0F, 9.0F, 9.0F, 9.0F, 9.0F, 9.0F, 9.0F};

        slarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(t[0], 2.0F, 1.0e-6F, "slarzt_ sets T(1,1)");
        ASSERT_EQ_FLT(t[1], 4.0F, 1.0e-6F, "slarzt_ forms T(2,1)");
        ASSERT_EQ_FLT(t[2], -10.0F, 1.0e-6F, "slarzt_ forms T(3,1)");
        ASSERT_EQ_FLT(t[4], -1.0F, 1.0e-6F, "slarzt_ sets T(2,2)");
        ASSERT_EQ_FLT(t[5], 1.5F, 1.0e-6F, "slarzt_ forms T(3,2)");
        ASSERT_EQ_FLT(t[8], 0.5F, 1.0e-6F, "slarzt_ sets T(3,3)");
    }
}

static void test_slarzt_zero_tau_zeroes_column(void) {
    TEST_CASE("Zero tau produces an identity reflector column");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        float v[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float tau[2] = {0.0F, 5.0F};
        float t[4] = {9.0F, 8.0F, 7.0F, 6.0F};

        slarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(t[0], 0.0F, 0.0F, "slarzt_ zeroes T(1,1) when tau is zero");
        ASSERT_EQ_FLT(t[1], 0.0F, 0.0F, "slarzt_ zeroes T(2,1) when tau is zero");
        ASSERT_EQ_FLT(t[3], 5.0F, 1.0e-6F, "slarzt_ keeps the nonzero trailing diagonal");
    }
}

static void test_slarzt_handles_zero_order_reflector(void) {
    TEST_CASE("n equals zero still produces the diagonal factors");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 0;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        float v[2] = {0.0F, 0.0F};
        float tau[2] = {3.0F, 4.0F};
        float t[4] = {9.0F, 8.0F, 7.0F, 6.0F};

        slarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(t[0], 3.0F, 1.0e-6F, "slarzt_ sets the first diagonal even when n is zero");
        ASSERT_EQ_FLT(t[1], 0.0F, 0.0F, "slarzt_ keeps the strict lower entry zero when n is zero");
        ASSERT_EQ_FLT(t[3], 4.0F, 1.0e-6F, "slarzt_ sets the trailing diagonal when n is zero");
    }
}

int main(void) {
    srand(42);
    test_slarzt_forms_lower_triangular_factor();
    test_slarzt_zero_tau_zeroes_column();
    test_slarzt_handles_zero_order_reflector();
    print_test_summary("slarzt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
