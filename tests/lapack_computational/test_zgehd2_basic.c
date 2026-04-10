/* Test for zgehd2_ */
#include "../test_common.h"
#include <string.h>

extern void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, double _Complex *tau,
                    double _Complex *work, int *info);

static void build_explicit_result(const double _Complex *input, double _Complex tau, double _Complex v2,
                                  double _Complex *result) {
    const int n = 3;
    double _Complex q[9] = {1.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                            0.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                            0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};
    double _Complex tmp[9];
    double _Complex v[2] = {1.0 + 0.0 * _Complex_I, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * n] -= tau * v[row] * conj(v[col]);
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double _Complex sum = 0.0 + 0.0 * _Complex_I;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[row + inner * n] * input[inner + col * n];
            }
            tmp[row + col * n] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double _Complex sum = 0.0 + 0.0 * _Complex_I;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[row + inner * n] * conj(q[col + inner * n]);
            }
            result[row + col * n] = sum;
        }
    }
}

static void test_zgehd2_basic(void) {
    TEST_SUITE("zgehd2_ basic");

    TEST_CASE("Rejects negative order");
    {
        int n = -1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {3.0 - 2.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = 0;

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, -1, "zgehd2_ negative n");
        ASSERT_EQ_DBL(creal(tau[0]), 3.0, 1.0e-15, "zgehd2_ negative n leaves tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), -2.0, 1.0e-15, "zgehd2_ negative n leaves tau imag");
    }

    TEST_CASE("Quick return preserves 1x1 input");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        double _Complex a[1] = {4.0 + 0.5 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 2.0 * _Complex_I};
        double _Complex work[1] = {2.0 + 0.0 * _Complex_I};
        int info = -1;

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "zgehd2_ 1x1 info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-15, "zgehd2_ 1x1 matrix real unchanged");
        ASSERT_EQ_DBL(cimag(a[0]), 0.5, 1.0e-15, "zgehd2_ 1x1 matrix imag unchanged");
        ASSERT_EQ_DBL(creal(tau[0]), -1.0, 1.0e-15, "zgehd2_ 1x1 tau real unchanged");
        ASSERT_EQ_DBL(cimag(tau[0]), 2.0, 1.0e-15, "zgehd2_ 1x1 tau imag unchanged");
    }

    TEST_CASE("Matches explicit one-step similarity transform");
    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        double _Complex original[9] = {4.0 + 0.0 * _Complex_I, 3.0 - 1.0 * _Complex_I, 1.0 + 2.0 * _Complex_I,
                                       2.0 + 1.0 * _Complex_I, 5.0 + 0.0 * _Complex_I, 6.0 - 1.0 * _Complex_I,
                                       7.0 - 2.0 * _Complex_I, 8.0 + 1.0 * _Complex_I, 9.0 + 0.0 * _Complex_I};
        double _Complex a[9];
        double _Complex tau[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex work[3] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex expected[9];
        int info = -1;

        memcpy(a, original, sizeof(a));
        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "zgehd2_ 3x3 info");
        ASSERT_TRUE(cabs(tau[0]) > 0.0, "zgehd2_ generates reflector");
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_DBL(creal(a[row + col * lda]), creal(expected[row + col * lda]), 1.0e-12,
                                  "zgehd2_ Hessenberg entry real matches explicit transform");
                    ASSERT_EQ_DBL(cimag(a[row + col * lda]), cimag(expected[row + col * lda]), 1.0e-12,
                                  "zgehd2_ Hessenberg entry imag matches explicit transform");
                }
            }
        }
    }
}

int main(void) {
    test_zgehd2_basic();
    print_test_summary("zgehd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
