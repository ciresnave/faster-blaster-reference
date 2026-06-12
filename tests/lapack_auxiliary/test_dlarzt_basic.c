/* Tests for dlarzt_ */
#include "../test_common.h"

extern void dlarzt_(char *direct, char *storev, int *n, int *k, double *v, int *ldv, double *tau, double *t, int *ldt);

static void test_dlarzt_forms_lower_triangular_factor(void) {
    TEST_SUITE("dlarzt_ basic");
    TEST_CASE("Forms the backward rowwise triangular factor");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 3;
        int k = 3;
        int ldv = 3;
        int ldt = 3;
        double v[9] = {1.0, 0.0, 4.0, 2.0, 1.0, 0.0, 0.0, 3.0, 1.0};
        double tau[3] = {2.0, -1.0, 0.5};
        double t[9] = {9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0};

        dlarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(t[0], 2.0, 1.0e-12, "dlarzt_ sets T(1,1)");
        ASSERT_EQ_DBL(t[1], 4.0, 1.0e-12, "dlarzt_ forms T(2,1)");
        ASSERT_EQ_DBL(t[2], -10.0, 1.0e-12, "dlarzt_ forms T(3,1)");
        ASSERT_EQ_DBL(t[4], -1.0, 1.0e-12, "dlarzt_ sets T(2,2)");
        ASSERT_EQ_DBL(t[5], 1.5, 1.0e-12, "dlarzt_ forms T(3,2)");
        ASSERT_EQ_DBL(t[8], 0.5, 1.0e-12, "dlarzt_ sets T(3,3)");
    }
}

static void test_dlarzt_zero_tau_zeroes_column(void) {
    TEST_CASE("Zero tau produces an identity reflector column");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        double v[4] = {1.0, 3.0, 2.0, 4.0};
        double tau[2] = {0.0, 5.0};
        double t[4] = {9.0, 8.0, 7.0, 6.0};

        dlarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(t[0], 0.0, 0.0, "dlarzt_ zeroes T(1,1) when tau is zero");
        ASSERT_EQ_DBL(t[1], 0.0, 0.0, "dlarzt_ zeroes T(2,1) when tau is zero");
        ASSERT_EQ_DBL(t[3], 5.0, 1.0e-12, "dlarzt_ keeps the nonzero trailing diagonal");
    }
}

static void test_dlarzt_handles_zero_order_reflector(void) {
    TEST_CASE("n equals zero still produces the diagonal factors");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 0;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        double v[2] = {0.0, 0.0};
        double tau[2] = {3.0, 4.0};
        double t[4] = {9.0, 8.0, 7.0, 6.0};

        dlarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(t[0], 3.0, 1.0e-12, "dlarzt_ sets the first diagonal even when n is zero");
        ASSERT_EQ_DBL(t[1], 0.0, 0.0, "dlarzt_ keeps the strict lower entry zero when n is zero");
        ASSERT_EQ_DBL(t[3], 4.0, 1.0e-12, "dlarzt_ sets the trailing diagonal when n is zero");
    }
}

int main(void) {
    srand(42);
    test_dlarzt_forms_lower_triangular_factor();
    test_dlarzt_zero_tau_zeroes_column();
    test_dlarzt_handles_zero_order_reflector();
    print_test_summary("dlarzt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
