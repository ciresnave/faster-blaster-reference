/* Test for zunghr_ */
#include "../test_common.h"

extern void zunghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

static void build_expected_q(double tau, double _Complex v2, double _Complex *q) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + col * 3] = (row == col) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
        }
    }

    const double _Complex v[2] = {1.0 + 0.0 * _Complex_I, v2};
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * 3] -= tau * v[row] * conj(v[col]);
        }
    }
}

static void test_zunghr_basic(void) {
    TEST_SUITE("zunghr_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zunghr_ negative n");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        double _Complex a[9] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[2] = {1.5238095238095237 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunghr_ workspace query info");
        ASSERT_TRUE(creal(work[0]) >= 3.0, "zunghr_ workspace query size");
    }

    TEST_CASE("Builds explicit unitary matrix from one reflector");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        double _Complex a[9] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.25 + 0.5 * _Complex_I,
                                0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                                0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex tau[2] = {1.5238095238095237 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex work[3] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex expected[9];

        build_expected_q(creal(tau[0]), a[2], expected);
        zunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zunghr_ reflector case info");
        for (int idx = 0; idx < 9; ++idx) {
            ASSERT_EQ_DBL(creal(a[idx]), creal(expected[idx]), 1.0e-12, "zunghr_ matrix real matches expected Q");
            ASSERT_EQ_DBL(cimag(a[idx]), cimag(expected[idx]), 1.0e-12, "zunghr_ matrix imag matches expected Q");
        }
    }
}

int main(void) {
    test_zunghr_basic();
    print_test_summary("zunghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
