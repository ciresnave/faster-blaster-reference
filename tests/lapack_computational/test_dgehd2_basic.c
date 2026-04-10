/* Test for dgehd2_ */
#include "../test_common.h"
#include <string.h>

extern void dgehd2_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *info);

static void build_explicit_result(const double *input, double tau, double v2, double *result) {
    const int n = 3;
    double q[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    double tmp[9];
    double v[2] = {1.0, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * n] -= tau * v[row] * v[col];
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double sum = 0.0;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[row + inner * n] * input[inner + col * n];
            }
            tmp[row + col * n] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double sum = 0.0;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[row + inner * n] * q[inner + col * n];
            }
            result[row + col * n] = sum;
        }
    }
}

static void test_dgehd2_basic(void) {
    TEST_SUITE("dgehd2_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        double a[1] = {0.0};
        double tau[1] = {3.0};
        double work[1] = {0.0};
        int info = 0;

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, -1, "dgehd2_ negative n");
        ASSERT_EQ_DBL(tau[0], 3.0, 1.0e-15, "dgehd2_ negative n leaves tau");
    }

    TEST_CASE("Quick return preserves 1x1 input");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        double a[1] = {4.0};
        double tau[1] = {-1.0};
        double work[1] = {2.0};
        int info = -1;

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "dgehd2_ 1x1 info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-15, "dgehd2_ 1x1 matrix unchanged");
        ASSERT_EQ_DBL(tau[0], -1.0, 1.0e-15, "dgehd2_ 1x1 tau unchanged");
    }

    TEST_CASE("Matches explicit one-step similarity transform");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        double original[9] = {4.0, 3.0, 1.0, 2.0, 5.0, 6.0, 7.0, 8.0, 9.0};
        double a[9];
        double tau[2] = {0.0, 0.0};
        double work[3] = {0.0, 0.0, 0.0};
        double expected[9];
        int info = -1;

        memcpy(a, original, sizeof(a));
        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "dgehd2_ 3x3 info");
        ASSERT_TRUE(fabs(tau[0]) > 0.0, "dgehd2_ generates reflector");
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_DBL(a[row + col * lda], expected[row + col * lda], 1.0e-12,
                                  "dgehd2_ Hessenberg entry matches explicit transform");
                }
            }
        }
    }
}

int main(void) {
    test_dgehd2_basic();
    print_test_summary("dgehd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
