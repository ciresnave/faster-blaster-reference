/* Tests for clarzt_ */
#include "../test_common.h"

extern void clarzt_(char *direct, char *storev, int *n, int *k, float _Complex *v, int *ldv, float _Complex *tau,
                    float _Complex *t, int *ldt);

static void test_clarzt_forms_lower_triangular_factor(void) {
    TEST_SUITE("clarzt_ basic");
    TEST_CASE("Forms the backward rowwise triangular factor with conjugation");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 3;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        float _Complex v[6] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F), csetf(2.0F, 0.0F),
                               csetf(1.0F, 2.0F), csetf(0.0F, -1.0F), csetf(3.0F, 0.0F)};
        float _Complex tau[2] = {csetf(1.0F, -1.0F), csetf(2.0F, 1.0F)};
        float _Complex t[4] = {csetf(9.0F, 9.0F), csetf(9.0F, 9.0F), csetf(9.0F, 9.0F), csetf(9.0F, 9.0F)};

        clarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(cabsf(t[0] - csetf(1.0F, -1.0F)), 0.0F, 1.0e-5F, "clarzt_ sets T(1,1)");
        ASSERT_EQ_FLT(cabsf(t[1] - csetf(-13.0F, -9.0F)), 0.0F, 1.0e-4F, "clarzt_ forms T(2,1)");
        ASSERT_EQ_FLT(cabsf(t[3] - csetf(2.0F, 1.0F)), 0.0F, 1.0e-5F, "clarzt_ sets T(2,2)");
    }
}

static void test_clarzt_zero_tau_zeroes_column(void) {
    TEST_CASE("Zero tau produces an identity reflector column");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        float _Complex v[4] = {csetf(1.0F, 0.0F), csetf(3.0F, 0.0F), csetf(2.0F, 1.0F), csetf(4.0F, -1.0F)};
        float _Complex tau[2] = {csetf(0.0F, 0.0F), csetf(5.0F, -1.0F)};
        float _Complex t[4] = {csetf(9.0F, 9.0F), csetf(8.0F, 8.0F), csetf(7.0F, 7.0F), csetf(6.0F, 6.0F)};

        clarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(cabsf(t[0]), 0.0F, 0.0F, "clarzt_ zeroes T(1,1) when tau is zero");
        ASSERT_EQ_FLT(cabsf(t[1]), 0.0F, 0.0F, "clarzt_ zeroes T(2,1) when tau is zero");
        ASSERT_EQ_FLT(cabsf(t[3] - csetf(5.0F, -1.0F)), 0.0F, 1.0e-5F, "clarzt_ keeps the nonzero trailing diagonal");
    }
}

static void test_clarzt_handles_zero_order_reflector(void) {
    TEST_CASE("n equals zero still produces the diagonal factors");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 0;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        float _Complex v[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
        float _Complex tau[2] = {csetf(3.0F, 2.0F), csetf(4.0F, -1.0F)};
        float _Complex t[4] = {csetf(9.0F, 9.0F), csetf(8.0F, 8.0F), csetf(7.0F, 7.0F), csetf(6.0F, 6.0F)};

        clarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(cabsf(t[0] - csetf(3.0F, 2.0F)), 0.0F, 1.0e-5F,
                      "clarzt_ sets the first diagonal even when n is zero");
        ASSERT_EQ_FLT(cabsf(t[1]), 0.0F, 0.0F, "clarzt_ keeps the strict lower entry zero when n is zero");
        ASSERT_EQ_FLT(cabsf(t[3] - csetf(4.0F, -1.0F)), 0.0F, 1.0e-5F,
                      "clarzt_ sets the trailing diagonal when n is zero");
    }
}

int main(void) {
    srand(42);
    test_clarzt_forms_lower_triangular_factor();
    test_clarzt_zero_tau_zeroes_column();
    test_clarzt_handles_zero_order_reflector();
    print_test_summary("clarzt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
