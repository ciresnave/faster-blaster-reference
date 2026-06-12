/* Tests for zlarzt_ */
#include "../test_common.h"

extern void zlarzt_(char *direct, char *storev, int *n, int *k, double _Complex *v, int *ldv, double _Complex *tau,
                    double _Complex *t, int *ldt);

static void test_zlarzt_forms_lower_triangular_factor(void) {
    TEST_SUITE("zlarzt_ basic");
    TEST_CASE("Forms the backward rowwise triangular factor with conjugation");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 3;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        double _Complex v[6] = {cset(1.0, 1.0), cset(2.0, -1.0), cset(2.0, 0.0),
                                cset(1.0, 2.0), cset(0.0, -1.0), cset(3.0, 0.0)};
        double _Complex tau[2] = {cset(1.0, -1.0), cset(2.0, 1.0)};
        double _Complex t[4] = {cset(9.0, 9.0), cset(9.0, 9.0), cset(9.0, 9.0), cset(9.0, 9.0)};

        zlarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(cabs(t[0] - cset(1.0, -1.0)), 0.0, 1.0e-12, "zlarzt_ sets T(1,1)");
        ASSERT_EQ_DBL(cabs(t[1] - cset(-13.0, -9.0)), 0.0, 1.0e-12, "zlarzt_ forms T(2,1)");
        ASSERT_EQ_DBL(cabs(t[3] - cset(2.0, 1.0)), 0.0, 1.0e-12, "zlarzt_ sets T(2,2)");
    }
}

static void test_zlarzt_zero_tau_zeroes_column(void) {
    TEST_CASE("Zero tau produces an identity reflector column");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        double _Complex v[4] = {cset(1.0, 0.0), cset(3.0, 0.0), cset(2.0, 1.0), cset(4.0, -1.0)};
        double _Complex tau[2] = {cset(0.0, 0.0), cset(5.0, -1.0)};
        double _Complex t[4] = {cset(9.0, 9.0), cset(8.0, 8.0), cset(7.0, 7.0), cset(6.0, 6.0)};

        zlarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(cabs(t[0]), 0.0, 0.0, "zlarzt_ zeroes T(1,1) when tau is zero");
        ASSERT_EQ_DBL(cabs(t[1]), 0.0, 0.0, "zlarzt_ zeroes T(2,1) when tau is zero");
        ASSERT_EQ_DBL(cabs(t[3] - cset(5.0, -1.0)), 0.0, 1.0e-12, "zlarzt_ keeps the nonzero trailing diagonal");
    }
}

static void test_zlarzt_handles_zero_order_reflector(void) {
    TEST_CASE("n equals zero still produces the diagonal factors");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 0;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        double _Complex v[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};
        double _Complex tau[2] = {cset(3.0, 2.0), cset(4.0, -1.0)};
        double _Complex t[4] = {cset(9.0, 9.0), cset(8.0, 8.0), cset(7.0, 7.0), cset(6.0, 6.0)};

        zlarzt_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(cabs(t[0] - cset(3.0, 2.0)), 0.0, 1.0e-12, "zlarzt_ sets the first diagonal even when n is zero");
        ASSERT_EQ_DBL(cabs(t[1]), 0.0, 0.0, "zlarzt_ keeps the strict lower entry zero when n is zero");
        ASSERT_EQ_DBL(cabs(t[3] - cset(4.0, -1.0)), 0.0, 1.0e-12, "zlarzt_ sets the trailing diagonal when n is zero");
    }
}

int main(void) {
    srand(42);
    test_zlarzt_forms_lower_triangular_factor();
    test_zlarzt_zero_tau_zeroes_column();
    test_zlarzt_handles_zero_order_reflector();
    print_test_summary("zlarzt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
