/* Deterministic tests for dhqr_. */
#include "../test_common.h"
#include <stdlib.h>

extern void dhqr_(int *m, int *n, double *h, int *ldh, double *tau, int *info);

static void test_dhqr_basic(void) {
    TEST_SUITE("dhqr_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int ldh = 1;
        int info = 0;
        double h[1] = {0.0};
        double tau[1] = {0.0};

        dhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -1, "dhqr_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        dhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -2, "dhqr_ rejects negative n");
    }

    TEST_CASE("1x1 factorization leaves positive scalar unchanged");
    {
        int m = 1;
        int n = 1;
        int ldh = 1;
        int info = -1;
        double h[1] = {3.0};
        double tau[1] = {-1.0};

        dhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "dhqr_ accepts 1x1 input");
        ASSERT_EQ_DBL(h[0], 3.0, 1.0e-12, "dhqr_ keeps positive 1x1 diagonal entry");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "dhqr_ returns zero reflector for positive 1x1 input");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int ldh = 2;
        int info = -1;
        double h[2] = {3.0, 4.0};
        double tau[1] = {0.0};

        dhqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "dhqr_ accepts 2x1 input");
        ASSERT_EQ_DBL(h[0], -5.0, 1.0e-12, "dhqr_ stores the reflected R entry");
        ASSERT_EQ_DBL(h[1], 0.5, 1.0e-12, "dhqr_ stores the Householder vector below the diagonal");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dhqr_ returns the expected Householder scalar");
    }
}

int main(void) {
    srand(42);
    test_dhqr_basic();
    print_test_summary("dhqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
