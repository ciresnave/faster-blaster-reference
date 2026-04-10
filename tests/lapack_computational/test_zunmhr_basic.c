/* Test for zunmhr_ */
#include "../test_common.h"

extern void zunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);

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

static void apply_right_conj_transpose(const double _Complex *q, const double _Complex *input,
                                       double _Complex *output) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 2; ++row) {
            double _Complex sum = 0.0 + 0.0 * _Complex_I;
            for (int inner = 0; inner < 3; ++inner) {
                sum += input[row + inner * 2] * conj(q[col + inner * 3]);
            }
            output[row + col * 2] = sum;
        }
    }
}

static void test_zunmhr_basic(void) {
    TEST_SUITE("zunmhr_ basic");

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
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "zunmhr_ invalid trans");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        char side = 'R';
        char trans = 'C';
        int m = 2;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int ldc = 2;
        int lwork = -1;
        int info = -1;
        double _Complex a[9] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[2] = {1.5238095238095237 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex c[6] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmhr_ workspace query info");
        ASSERT_TRUE(creal(work[0]) >= 2.0, "zunmhr_ workspace query size");
    }

    TEST_CASE("Applies Q conjugate transpose from the right");
    {
        char side = 'R';
        char trans = 'C';
        int m = 2;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int ldc = 2;
        int lwork = 2;
        int info = -1;
        double _Complex a[9] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.25 + 0.5 * _Complex_I,
                                0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                                0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex tau[2] = {1.5238095238095237 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex c[6] = {1.0 + 0.0 * _Complex_I, 2.0 + 1.0 * _Complex_I, 3.0 - 1.0 * _Complex_I,
                                4.0 + 0.5 * _Complex_I, 5.0 + 0.0 * _Complex_I, 6.0 - 0.5 * _Complex_I};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex q[9];
        double _Complex expected[6];

        build_expected_q(creal(tau[0]), a[2], q);
        apply_right_conj_transpose(q, c, expected);
        zunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zunmhr_ apply info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_DBL(creal(c[idx]), creal(expected[idx]), 1.0e-12,
                          "zunmhr_ result real matches explicit application");
            ASSERT_EQ_DBL(cimag(c[idx]), cimag(expected[idx]), 1.0e-12,
                          "zunmhr_ result imag matches explicit application");
        }
    }
}

int main(void) {
    test_zunmhr_basic();
    print_test_summary("zunmhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
