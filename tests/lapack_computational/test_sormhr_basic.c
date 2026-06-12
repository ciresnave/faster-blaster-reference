/* Test for sormhr_ */
#include "../test_common.h"
#include <blas_reference.h>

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

static void apply_left(const float *q, const float *input, float *output) {
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 3; ++row) {
            float sum = 0.0f;
            for (int inner = 0; inner < 3; ++inner) {
                sum += q[row + inner * 3] * input[inner + col * 3];
            }
            output[row + col * 3] = sum;
        }
    }
}

static void apply_right_transpose(const float *q, const float *input, float *output) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 2; ++row) {
            float sum = 0.0f;
            for (int inner = 0; inner < 3; ++inner) {
                sum += input[row + inner * 2] * q[col + inner * 3];
            }
            output[row + col * 2] = sum;
        }
    }
}

static void test_sormhr_basic(void) {
    TEST_SUITE("sormhr_ basic");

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
        float a[1] = {0.0f};
        float tau[1] = {0.0f};
        float c[1] = {1.0f};
        float work[1] = {0.0f};

        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sormhr_ invalid side");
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
        float a[9] = {0.0f};
        float tau[2] = {1.6f, 0.0f};
        float c[6] = {0.0f};
        float work[1] = {0.0f};

        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormhr_ workspace query info");
        ASSERT_TRUE(work[0] >= 2.0f, "sormhr_ workspace query size");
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
        float a[9] = {0.0f, 0.0f, -0.5f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float tau[2] = {1.6f, 0.0f};
        float c[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
        float work[2] = {0.0f, 0.0f};
        float q[9];
        float expected[6];

        build_expected_q(tau[0], a[2], q);
        apply_left(q, c, expected);
        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sormhr_ apply info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_FLT(c[idx], expected[idx], 1.0e-5f, "sormhr_ result matches explicit application");
        }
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
        float a[9] = {0.0f, 0.0f, -0.5f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float tau[2] = {1.6f, 0.0f};
        float c[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
        float work[2] = {0.0f, 0.0f};
        float q[9];
        float expected[6];

        build_expected_q(tau[0], a[2], q);
        apply_right_transpose(q, c, expected);
        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sormhr_ right transpose info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_FLT(c[idx], expected[idx], 1.0e-5f, "sormhr_ right transpose matches explicit application");
        }
    }
}

int main(void) {
    test_sormhr_basic();
    print_test_summary("sormhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
