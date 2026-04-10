/* Test for cunmhr_ */
#include "../test_common.h"

extern void cunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);

static void build_expected_q(float tau, float _Complex v2, float _Complex *q) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + col * 3] = (row == col) ? (1.0f + 0.0f * _Complex_I) : (0.0f + 0.0f * _Complex_I);
        }
    }

    const float _Complex v[2] = {1.0f + 0.0f * _Complex_I, v2};
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * 3] -= tau * v[row] * conjf(v[col]);
        }
    }
}

static void apply_left(const float _Complex *q, const float _Complex *input, float _Complex *output) {
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 3; ++row) {
            float _Complex sum = 0.0f + 0.0f * _Complex_I;
            for (int inner = 0; inner < 3; ++inner) {
                sum += q[row + inner * 3] * input[inner + col * 3];
            }
            output[row + col * 3] = sum;
        }
    }
}

static void test_cunmhr_basic(void) {
    TEST_SUITE("cunmhr_ basic");

    TEST_CASE("Rejects invalid side");
    {
        char side = 'X';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex tau[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex c[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};

        cunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cunmhr_ invalid side");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        char side = 'L';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int ldc = 3;
        int lwork = -1;
        int info = -1;
        float _Complex a[9] = {0.0f + 0.0f * _Complex_I};
        float _Complex tau[2] = {1.5238096f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex c[6] = {0.0f + 0.0f * _Complex_I};
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};

        cunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmhr_ workspace query info");
        ASSERT_TRUE(crealf(work[0]) >= 2.0f, "cunmhr_ workspace query size");
    }

    TEST_CASE("Applies Q from the left");
    {
        char side = 'L';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int ldc = 3;
        int lwork = 2;
        int info = -1;
        float _Complex a[9] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.25f + 0.5f * _Complex_I,
                               0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I,
                               0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex tau[2] = {1.5238096f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex c[6] = {1.0f + 0.0f * _Complex_I, 2.0f + 1.0f * _Complex_I, 3.0f - 1.0f * _Complex_I,
                               4.0f + 0.5f * _Complex_I, 5.0f + 0.0f * _Complex_I, 6.0f - 0.5f * _Complex_I};
        float _Complex work[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex q[9];
        float _Complex expected[6];

        build_expected_q(crealf(tau[0]), a[2], q);
        apply_left(q, c, expected);
        cunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cunmhr_ apply info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_FLT(crealf(c[idx]), crealf(expected[idx]), 1.0e-5f,
                          "cunmhr_ result real matches explicit application");
            ASSERT_EQ_FLT(cimagf(c[idx]), cimagf(expected[idx]), 1.0e-5f,
                          "cunmhr_ result imag matches explicit application");
        }
    }
}

int main(void) {
    test_cunmhr_basic();
    print_test_summary("cunmhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
