/* Test for cgehd2_ */
#include "../test_common.h"
#include <string.h>

extern void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                    int *info);

static void build_explicit_result(const float _Complex *input, float _Complex tau, float _Complex v2,
                                  float _Complex *result) {
    const int n = 3;
    float _Complex q[9] = {1.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I,
                           0.0f + 0.0f * _Complex_I, 1.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I,
                           0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 1.0f + 0.0f * _Complex_I};
    float _Complex tmp[9];
    float _Complex v[2] = {1.0f + 0.0f * _Complex_I, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * n] -= tau * v[row] * conjf(v[col]);
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float _Complex sum = 0.0f + 0.0f * _Complex_I;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[row + inner * n] * input[inner + col * n];
            }
            tmp[row + col * n] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float _Complex sum = 0.0f + 0.0f * _Complex_I;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[row + inner * n] * conjf(q[col + inner * n]);
            }
            result[row + col * n] = sum;
        }
    }
}

static void test_cgehd2_basic(void) {
    TEST_SUITE("cgehd2_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        float _Complex a[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex tau[1] = {3.0f - 2.0f * _Complex_I};
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};
        int info = 0;

        cgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, -1, "cgehd2_ negative n");
        ASSERT_EQ_FLT(crealf(tau[0]), 3.0f, 1.0e-6f, "cgehd2_ negative n leaves tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), -2.0f, 1.0e-6f, "cgehd2_ negative n leaves tau imag");
    }

    TEST_CASE("Quick return preserves 1x1 input");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        float _Complex a[1] = {4.0f + 0.5f * _Complex_I};
        float _Complex tau[1] = {-1.0f + 2.0f * _Complex_I};
        float _Complex work[1] = {2.0f + 0.0f * _Complex_I};
        int info = -1;

        cgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "cgehd2_ 1x1 info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0f, 1.0e-6f, "cgehd2_ 1x1 matrix real unchanged");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.5f, 1.0e-6f, "cgehd2_ 1x1 matrix imag unchanged");
        ASSERT_EQ_FLT(crealf(tau[0]), -1.0f, 1.0e-6f, "cgehd2_ 1x1 tau real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[0]), 2.0f, 1.0e-6f, "cgehd2_ 1x1 tau imag unchanged");
    }

    TEST_CASE("Matches explicit one-step similarity transform");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        float _Complex original[9] = {4.0f + 0.0f * _Complex_I, 3.0f - 1.0f * _Complex_I, 1.0f + 2.0f * _Complex_I,
                                      2.0f + 1.0f * _Complex_I, 5.0f + 0.0f * _Complex_I, 6.0f - 1.0f * _Complex_I,
                                      7.0f - 2.0f * _Complex_I, 8.0f + 1.0f * _Complex_I, 9.0f + 0.0f * _Complex_I};
        float _Complex a[9];
        float _Complex tau[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex work[3] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex expected[9];
        int info = -1;

        memcpy(a, original, sizeof(a));
        cgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "cgehd2_ 3x3 info");
        ASSERT_TRUE(cabsf(tau[0]) > 0.0f, "cgehd2_ generates reflector");
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_FLT(crealf(a[row + col * lda]), crealf(expected[row + col * lda]), 2.0e-4f,
                                  "cgehd2_ Hessenberg entry real matches explicit transform");
                    ASSERT_EQ_FLT(cimagf(a[row + col * lda]), cimagf(expected[row + col * lda]), 2.0e-4f,
                                  "cgehd2_ Hessenberg entry imag matches explicit transform");
                }
            }
        }
    }
}

int main(void) {
    test_cgehd2_basic();
    print_test_summary("cgehd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
