/* Test for cunghr_ */
#include "../test_common.h"

extern void cunghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);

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

static void test_cunghr_basic(void) {
    TEST_SUITE("cunghr_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float _Complex a[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex tau[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};

        cunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "cunghr_ negative n");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        float _Complex a[9] = {0.0f + 0.0f * _Complex_I};
        float _Complex tau[2] = {1.5238096f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};

        cunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunghr_ workspace query info");
        ASSERT_TRUE(crealf(work[0]) >= 3.0f, "cunghr_ workspace query size");
    }

    TEST_CASE("Builds explicit unitary matrix from one reflector");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        float _Complex a[9] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.25f + 0.5f * _Complex_I,
                               0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I,
                               0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex tau[2] = {1.5238096f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex work[3] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex expected[9];

        build_expected_q(crealf(tau[0]), a[2], expected);
        cunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cunghr_ reflector case info");
        for (int idx = 0; idx < 9; ++idx) {
            ASSERT_EQ_FLT(crealf(a[idx]), crealf(expected[idx]), 1.0e-5f, "cunghr_ matrix real matches expected Q");
            ASSERT_EQ_FLT(cimagf(a[idx]), cimagf(expected[idx]), 1.0e-5f, "cunghr_ matrix imag matches expected Q");
        }
    }
}

int main(void) {
    test_cunghr_basic();
    print_test_summary("cunghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
