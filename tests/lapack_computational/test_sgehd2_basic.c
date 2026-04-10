/* Test for sgehd2_ */
#include "../test_common.h"
#include <string.h>

extern void sgehd2_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work, int *info);

static void build_explicit_result(const float *input, float tau, float v2, float *result) {
    const int n = 3;
    float q[9] = {1.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f};
    float tmp[9];
    float v[2] = {1.0f, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * n] -= tau * v[row] * v[col];
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float sum = 0.0f;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[row + inner * n] * input[inner + col * n];
            }
            tmp[row + col * n] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float sum = 0.0f;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[row + inner * n] * q[inner + col * n];
            }
            result[row + col * n] = sum;
        }
    }
}

static void test_sgehd2_basic(void) {
    TEST_SUITE("sgehd2_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        float a[1] = {0.0f};
        float tau[1] = {3.0f};
        float work[1] = {0.0f};
        int info = 0;

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, -1, "sgehd2_ negative n");
        ASSERT_EQ_FLT(tau[0], 3.0f, 1.0e-6f, "sgehd2_ negative n leaves tau");
    }

    TEST_CASE("Quick return preserves 1x1 input");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        float a[1] = {4.0f};
        float tau[1] = {-1.0f};
        float work[1] = {2.0f};
        int info = -1;

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "sgehd2_ 1x1 info");
        ASSERT_EQ_FLT(a[0], 4.0f, 1.0e-6f, "sgehd2_ 1x1 matrix unchanged");
        ASSERT_EQ_FLT(tau[0], -1.0f, 1.0e-6f, "sgehd2_ 1x1 tau unchanged");
    }

    TEST_CASE("Matches explicit one-step similarity transform");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        float original[9] = {4.0f, 3.0f, 1.0f, 2.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f};
        float a[9];
        float tau[2] = {0.0f, 0.0f};
        float work[3] = {0.0f, 0.0f, 0.0f};
        float expected[9];
        int info = -1;

        memcpy(a, original, sizeof(a));
        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "sgehd2_ 3x3 info");
        ASSERT_TRUE(fabsf(tau[0]) > 0.0f, "sgehd2_ generates reflector");
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_FLT(a[row + col * lda], expected[row + col * lda], 1.0e-4f,
                                  "sgehd2_ Hessenberg entry matches explicit transform");
                }
            }
        }
    }
}

int main(void) {
    test_sgehd2_basic();
    print_test_summary("sgehd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
