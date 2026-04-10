/* Test for sorghr_ */
#include "../test_common.h"

extern void sorghr_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

static void build_expected_q(float tau, float v2, float *q) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + col * 3] = (row == col) ? 1.0f : 0.0f;
        }
    }

    const float v[2] = {1.0f, v2};
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * 3] -= tau * v[row] * v[col];
        }
    }
}

static void test_sorghr_basic(void) {
    TEST_SUITE("sorghr_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        float a[1] = {0.0f};
        float tau[1] = {1.0f};
        float work[1] = {0.0f};

        sorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sorghr_ negative n");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        float a[9] = {0.0f};
        float tau[2] = {1.6f, 0.0f};
        float work[1] = {0.0f};

        sorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sorghr_ workspace query info");
        ASSERT_TRUE(work[0] >= 3.0f, "sorghr_ workspace query size");
    }

    TEST_CASE("Builds explicit orthogonal matrix from one reflector");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        float a[9] = {0.0f, 0.0f, -0.5f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float tau[2] = {1.6f, 0.0f};
        float work[3] = {0.0f, 0.0f, 0.0f};
        float expected[9];

        build_expected_q(tau[0], a[2], expected);
        sorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sorghr_ reflector case info");
        for (int idx = 0; idx < 9; ++idx) {
            ASSERT_EQ_FLT(a[idx], expected[idx], 1.0e-5f, "sorghr_ matrix matches expected Q");
        }
    }
}

int main(void) {
    test_sorghr_basic();
    print_test_summary("sorghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
