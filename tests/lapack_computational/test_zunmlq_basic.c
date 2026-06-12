/* Deterministic tests for zunmlq_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void assert_complex_close_d(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void zunmlq_apply_expected_left_reflector(int start_row, int m, int n, double _Complex tau, const double *tail,
                                                 double _Complex *c, int ldc) {
    for (int column = 0; column < n; ++column) {
        double _Complex projection = c[start_row + column * ldc];

        for (int row = start_row + 1; row < m; ++row) {
            projection += tail[row - start_row - 1] * c[row + column * ldc];
        }

        projection *= tau;
        c[start_row + column * ldc] -= projection;
        for (int row = start_row + 1; row < m; ++row) {
            c[row + column * ldc] -= projection * tail[row - start_row - 1];
        }
    }
}

static void test_zunmlq_basic(void) {
    TEST_SUITE("zunmlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {(0.0 + 0.0 * _Complex_I)};
        double _Complex c[4] = {(1.0 + 1.0 * _Complex_I), (3.0 + 0.0 * _Complex_I), (2.0 - 2.0 * _Complex_I),
                                (4.0 + 1.0 * _Complex_I)};
        int ldc = 2;
        double _Complex work[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lwork = 2;
        int info = -1;

        zunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmlq_ accepts zero tau");
        ASSERT_EQ_DBL(creal(c[0]), 1.0, 1.0e-12, "zunmlq_ leaves c(0,0) real part unchanged");
        ASSERT_EQ_DBL(cimag(c[0]), 1.0, 1.0e-12, "zunmlq_ leaves c(0,0) imaginary part unchanged");
        ASSERT_EQ_DBL(creal(c[2]), 2.0, 1.0e-12, "zunmlq_ leaves c(0,1) real part unchanged");
        ASSERT_EQ_DBL(cimag(c[2]), -2.0, 1.0e-12, "zunmlq_ leaves c(0,1) imaginary part unchanged");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double _Complex a[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lda = 1;
        double _Complex tau[1] = {(2.0 + 0.0 * _Complex_I)};
        double _Complex c[4] = {(1.0 + 1.0 * _Complex_I), (3.0 + 0.0 * _Complex_I), (2.0 - 2.0 * _Complex_I),
                                (4.0 + 1.0 * _Complex_I)};
        int ldc = 2;
        double _Complex work[2] = {(0.0 + 0.0 * _Complex_I), (0.0 + 0.0 * _Complex_I)};
        int lwork = 2;
        int info = -1;

        zunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmlq_ applies a reflector from the left");
        ASSERT_EQ_DBL(creal(c[0]), -1.0, 1.0e-12, "zunmlq_ flips c(0,0) real part");
        ASSERT_EQ_DBL(cimag(c[0]), -1.0, 1.0e-12, "zunmlq_ flips c(0,0) imaginary part");
        ASSERT_EQ_DBL(creal(c[2]), -2.0, 1.0e-12, "zunmlq_ flips c(0,1) real part");
        ASSERT_EQ_DBL(cimag(c[2]), 2.0, 1.0e-12, "zunmlq_ flips c(0,1) imaginary part");
    }

    TEST_CASE("Multiple left reflectors use LAPACK forward order");
    {
        char side = 'L';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int k = 2;
        int lda = 2;
        int ldc = 3;
        int lwork = 2;
        int info = -1;
        double _Complex a[6] = {
            0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
            1.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
            0.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I,
        };
        double _Complex tau[2] = {1.0 + 0.0 * _Complex_I, 0.4 + 0.0 * _Complex_I};
        double _Complex c[6] = {
            1.0 + 1.0 * _Complex_I, 3.0 - 1.0 * _Complex_I, 5.0 + 2.0 * _Complex_I,
            2.0 - 0.5 * _Complex_I, 4.0 + 0.25 * _Complex_I, 6.0 - 2.0 * _Complex_I,
        };
        double _Complex expected[6];
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        const double first_tail[2] = {1.0, 0.0};
        const double second_tail[1] = {2.0};

        memcpy(expected, c, sizeof(c));

        zunmlq_apply_expected_left_reflector(0, m, n, tau[0], first_tail, expected, ldc);
        zunmlq_apply_expected_left_reflector(1, m, n, tau[1], second_tail, expected, ldc);

        zunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zunmlq_ multiple-reflector info");
        for (int index = 0; index < 6; ++index) {
            assert_complex_close_d(c[index], expected[index], 1.0e-12, "zunmlq_ multiple-reflector entry");
        }
    }
}

int main(void) {
    srand(42);
    test_zunmlq_basic();
    print_test_summary("zunmlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
