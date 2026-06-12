/* Deterministic tests for dhqr2_. */
#include "../test_common.h"
#include <stdlib.h>

extern void dhqr2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);

static void test_dhqr2_basic(void) {
    TEST_SUITE("dhqr2_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int lda = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -1, "dhqr2_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        dhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "dhqr2_ rejects negative n");
    }

    TEST_CASE("1x1 factorization returns zero reflector");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        double a[1] = {3.0};
        double tau[1] = {-1.0};
        double work[1] = {0.0};

        dhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dhqr2_ accepts 1x1 input");
        ASSERT_EQ_DBL(a[0], 3.0, 1.0e-12, "dhqr2_ leaves the 1x1 entry unchanged");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "dhqr2_ returns zero reflector for 1x1 input");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int info = -1;
        double a[2] = {3.0, 4.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dhqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "dhqr2_ accepts 2x1 input");
        ASSERT_EQ_DBL(a[0], -5.0, 1.0e-12, "dhqr2_ stores the reflected R entry");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0e-12, "dhqr2_ stores the Householder vector below the diagonal");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dhqr2_ returns the expected Householder scalar");
    }
}

int main(void) {
    srand(42);
    test_dhqr2_basic();
    print_test_summary("dhqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
