/* Tests for dlarft_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarft_(const char *direct, const char *storev, int *n, int *k, double *v, int *ldv, double *tau, double *t, int *ldt, int *info);

static void test_dlarft_basic(void) {
    TEST_SUITE("dlarft_ basic");

    TEST_CASE("Negative n reports info");
    {
        char direct = 'F';
        char storev = 'C';
        int n = -1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        double v[1] = {1.0};
        double tau[1] = {2.0};
        double t[1] = {0.0};
        int info = 0;

        dlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(-3, info, "dlarft negative n info");
    }

    TEST_CASE("k=1 copies tau to T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        double v[3] = {1.0, 2.0, 3.0};
        double tau[1] = {1.25};
        double t[1] = {0.0};
        int info = -1;

        dlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "dlarft basic info");
        ASSERT_EQ_DBL(t[0], 1.25, 1.0e-12, "dlarft basic diagonal");
    }

    TEST_CASE("Zero tau yields zero T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        double v[3] = {1.0, 2.0, 3.0};
        double tau[1] = {0.0};
        double t[1] = {9.0};
        int info = -1;

        dlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "dlarft zero tau info");
        ASSERT_EQ_DBL(t[0], 0.0, 1.0e-12, "dlarft zero tau diagonal");
    }

    TEST_CASE("Orthogonal reflectors stay diagonal");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 2;
        int ldv = 3;
        int ldt = 2;
        double v[6] = {1.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double tau[2] = {2.0, 3.0};
        double t[4] = {-1.0, -1.0, -1.0, -1.0};
        int info = -1;

        dlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "dlarft orthogonal info");
        ASSERT_EQ_DBL(t[0], 2.0, 1.0e-12, "dlarft orthogonal t00");
        ASSERT_EQ_DBL(t[1], 0.0, 1.0e-12, "dlarft orthogonal t10");
        ASSERT_EQ_DBL(t[2], 0.0, 1.0e-12, "dlarft orthogonal t01");
        ASSERT_EQ_DBL(t[3], 3.0, 1.0e-12, "dlarft orthogonal t11");
    }

    TEST_CASE("Backward rowwise k=1 copies tau");
    {
        char direct = 'B';
        char storev = 'R';
        int n = 3;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        double v[3] = {1.0, -2.0, 3.0};
        double tau[1] = {0.75};
        double t[1] = {0.0};
        int info = -1;

        dlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "dlarft backward rowwise info");
        ASSERT_EQ_DBL(t[0], 0.75, 1.0e-12, "dlarft backward rowwise diagonal");
    }
}

int main(void) {
    srand(42);
    test_dlarft_basic();
    print_test_summary("dlarft_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
