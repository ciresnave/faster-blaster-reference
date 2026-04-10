/* Test for dorghr_ */
#include "../test_common.h"

extern void dorghr_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork, int *info);

static void build_expected_q(double tau, double v2, double *q) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + col * 3] = (row == col) ? 1.0 : 0.0;
        }
    }

    const double v[2] = {1.0, v2};
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * 3] -= tau * v[row] * v[col];
        }
    }
}

static void test_dorghr_basic(void) {
    TEST_SUITE("dorghr_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {1.0};
        double work[1] = {0.0};

        dorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dorghr_ negative n");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        double a[9] = {0.0};
        double tau[2] = {1.6, 0.0};
        double work[1] = {0.0};

        dorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dorghr_ workspace query info");
        ASSERT_TRUE(work[0] >= 3.0, "dorghr_ workspace query size");
    }

    TEST_CASE("Builds explicit orthogonal matrix from one reflector");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        double a[9] = {0.0, 0.0, -0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double tau[2] = {1.6, 0.0};
        double work[3] = {0.0, 0.0, 0.0};
        double expected[9];

        build_expected_q(tau[0], a[2], expected);
        dorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dorghr_ reflector case info");
        for (int idx = 0; idx < 9; ++idx) {
            ASSERT_EQ_DBL(a[idx], expected[idx], 1.0e-12, "dorghr_ matrix matches expected Q");
        }
    }
}

int main(void) {
    test_dorghr_basic();
    print_test_summary("dorghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
