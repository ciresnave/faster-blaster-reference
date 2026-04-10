/* Test for dormhr_ */
#include "../test_common.h"

extern void dormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double *a, int *lda, double *tau,
                    double *c, int *ldc, double *work, int *lwork, int *info);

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

static void apply_right_transpose(const double *q, const double *input, double *output) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 2; ++row) {
            double sum = 0.0;
            for (int inner = 0; inner < 3; ++inner) {
                sum += input[row + inner * 2] * q[col + inner * 3];
            }
            output[row + col * 2] = sum;
        }
    }
}

static void test_dormhr_basic(void) {
    TEST_SUITE("dormhr_ basic");

    TEST_CASE("Rejects invalid trans");
    {
        char side = 'R';
        char trans = 'X';
        int m = 1;
        int n = 1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double c[1] = {1.0};
        double work[1] = {0.0};

        dormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dormhr_ invalid trans");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        char side = 'R';
        char trans = 'T';
        int m = 2;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int ldc = 2;
        int lwork = -1;
        int info = -1;
        double a[9] = {0.0};
        double tau[2] = {1.6, 0.0};
        double c[6] = {0.0};
        double work[1] = {0.0};

        dormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormhr_ workspace query info");
        ASSERT_TRUE(work[0] >= 2.0, "dormhr_ workspace query size");
    }

    TEST_CASE("Applies Q transpose from the right");
    {
        char side = 'R';
        char trans = 'T';
        int m = 2;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int ldc = 2;
        int lwork = 2;
        int info = -1;
        double a[9] = {0.0, 0.0, -0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double tau[2] = {1.6, 0.0};
        double c[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double work[2] = {0.0, 0.0};
        double q[9];
        double expected[6];

        build_expected_q(tau[0], a[2], q);
        apply_right_transpose(q, c, expected);
        dormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dormhr_ apply info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_DBL(c[idx], expected[idx], 1.0e-12, "dormhr_ result matches explicit application");
        }
    }
}

int main(void) {
    test_dormhr_basic();
    print_test_summary("dormhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
