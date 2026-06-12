/* Test for zunmtr_. */
#include "../test_common.h"
#include <blas_reference.h>

static void build_upper_q(double _Complex tau, double _Complex a01, double _Complex *q) {
    const double _Complex v[3] = {
        a01,
        1.0 + 0.0 * _Complex_I,
        0.0 + 0.0 * _Complex_I
    };

    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + col * 3] = (row == col) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
        }
    }

    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + col * 3] -= tau * v[row] * conj(v[col]);
        }
    }
}

static void apply_left(const double _Complex *q, const double _Complex *input, double _Complex *output, int m, int n,
                       int conjugate_transpose) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double _Complex sum = 0.0 + 0.0 * _Complex_I;
            for (int inner = 0; inner < m; ++inner) {
                double _Complex qel = conjugate_transpose ? conj(q[inner + row * m]) : q[row + inner * m];
                sum += qel * input[inner + col * m];
            }
            output[row + col * m] = sum;
        }
    }
}

static void apply_right(const double _Complex *input, const double _Complex *q, double _Complex *output, int m, int n,
                        int conjugate_transpose) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double _Complex sum = 0.0 + 0.0 * _Complex_I;
            for (int inner = 0; inner < n; ++inner) {
                double _Complex qel = conjugate_transpose ? conj(q[col + inner * n]) : q[inner + col * n];
                sum += input[row + inner * m] * qel;
            }
            output[row + col * m] = sum;
        }
    }
}

static void test_zunmtr_basic(void) {
    TEST_SUITE("zunmtr_ basic");

    TEST_CASE("Rejects invalid side");
    {
        char side = 'X';
        char uplo = 'U';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zunmtr_ invalid side");
    }

    TEST_CASE("Workspace query reports the LAPACK minimum");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldc = 3;
        int lwork = -1;
        int info = -1;
        double _Complex a[9] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[2] = {1.5238095238095237 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex c[6] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmtr_ workspace query info");
        ASSERT_TRUE(creal(work[0]) >= 2.0, "zunmtr_ workspace query size");
    }

    TEST_CASE("Quick return leaves matrix unchanged");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {7.0 + 0.5 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmtr_ quick return info");
        ASSERT_EQ_DBL(creal(c[0]), 7.0, 0.0, "zunmtr_ quick return preserves real part");
        ASSERT_EQ_DBL(cimag(c[0]), 0.5, 0.0, "zunmtr_ quick return preserves imag part");
    }

    TEST_CASE("Applies an upper reflector from the left");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldc = 3;
        int lwork = 2;
        int info = -1;
        const double _Complex a01 = 0.5 + 0.25 * _Complex_I;
        const double _Complex tau0 = 1.5238095238095237 + 0.0 * _Complex_I;
        double _Complex a[9] = {
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            a01,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I
        };
        double _Complex tau[2] = {tau0, 0.0 + 0.0 * _Complex_I};
        double _Complex c[6] = {
            1.0 + 0.0 * _Complex_I,
            2.0 + 1.0 * _Complex_I,
            3.0 - 1.0 * _Complex_I,
            4.0 + 0.5 * _Complex_I,
            5.0 + 0.0 * _Complex_I,
            6.0 - 0.5 * _Complex_I
        };
        double _Complex input[6];
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex q[9];
        double _Complex expected[6];

        for (int idx = 0; idx < 6; ++idx) {
            input[idx] = c[idx];
        }

        build_upper_q(tau0, a01, q);
        apply_left(q, input, expected, m, n, 0);
        zunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zunmtr_ left apply info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_DBL(creal(c[idx]), creal(expected[idx]), 1.0E-12,
                          "zunmtr_ left result real matches explicit reflector");
            ASSERT_EQ_DBL(cimag(c[idx]), cimag(expected[idx]), 1.0E-12,
                          "zunmtr_ left result imag matches explicit reflector");
        }
    }

    TEST_CASE("Applies an upper reflector from the right");
    {
        char side = 'R';
        char uplo = 'U';
        char trans = 'N';
        int m = 2;
        int n = 3;
        int lda = 3;
        int ldc = 2;
        int lwork = 2;
        int info = -1;
        const double _Complex a01 = 0.5 + 0.25 * _Complex_I;
        const double _Complex tau0 = 1.5238095238095237 + 0.0 * _Complex_I;
        double _Complex a[9] = {
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            a01,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I
        };
        double _Complex tau[2] = {tau0, 0.0 + 0.0 * _Complex_I};
        double _Complex c[6] = {
            1.0 + 0.0 * _Complex_I,
            2.0 + 0.5 * _Complex_I,
            3.0 + 1.0 * _Complex_I,
            4.0 - 0.5 * _Complex_I,
            5.0 + 0.0 * _Complex_I,
            6.0 + 0.25 * _Complex_I
        };
        double _Complex input[6];
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex q[9];
        double _Complex expected[6];

        for (int idx = 0; idx < 6; ++idx) {
            input[idx] = c[idx];
        }

        build_upper_q(tau0, a01, q);
        apply_right(input, q, expected, m, n, 0);
        zunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zunmtr_ right apply info");
        for (int idx = 0; idx < 6; ++idx) {
            ASSERT_EQ_DBL(creal(c[idx]), creal(expected[idx]), 1.0E-12,
                          "zunmtr_ right result real matches explicit reflector");
            ASSERT_EQ_DBL(cimag(c[idx]), cimag(expected[idx]), 1.0E-12,
                          "zunmtr_ right result imag matches explicit reflector");
        }
    }

    TEST_CASE("Applies conjugate transpose from the left");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'C';
        int m = 3;
        int n = 1;
        int lda = 3;
        int ldc = 3;
        int lwork = 1;
        int info = -1;
        double _Complex a[9] = {
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I
        };
        double _Complex tau[2] = {1.0 + 1.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex c[3] = {
            1.0 + 0.0 * _Complex_I,
            2.0 + 1.0 * _Complex_I,
            3.0 - 1.0 * _Complex_I
        };
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        const double _Complex expected[3] = {
            1.0 + 0.0 * _Complex_I,
            -1.0 + 2.0 * _Complex_I,
            3.0 - 1.0 * _Complex_I
        };

        zunmtr_(&side, &uplo, &trans, &m, &n, a, &lda, tau, c, &ldc, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zunmtr_ conjugate transpose info");
        for (int idx = 0; idx < 3; ++idx) {
            ASSERT_EQ_DBL(creal(c[idx]), creal(expected[idx]), 1.0E-12,
                          "zunmtr_ conjugate transpose real matches explicit reflector");
            ASSERT_EQ_DBL(cimag(c[idx]), cimag(expected[idx]), 1.0E-12,
                          "zunmtr_ conjugate transpose imag matches explicit reflector");
        }
    }
}

int main(void) {
    test_zunmtr_basic();
    print_test_summary("zunmtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
