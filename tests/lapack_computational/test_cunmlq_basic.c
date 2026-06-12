/* Deterministic tests for cunmlq_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void assert_complex_close_f(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void cunmlq_apply_expected_left_reflector(int start_row, int m, int n, float _Complex tau, const float *tail,
                                                 float _Complex *c, int ldc) {
    for (int column = 0; column < n; ++column) {
        float _Complex projection = c[start_row + column * ldc];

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

static void test_cunmlq_basic(void) {
    TEST_SUITE("cunmlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float _Complex a[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {(0.0F + 0.0F * _Complex_I)};
        float _Complex c[4] = {(1.0F + 1.0F * _Complex_I), (3.0F + 0.0F * _Complex_I), (2.0F - 2.0F * _Complex_I),
                               (4.0F + 1.0F * _Complex_I)};
        int ldc = 2;
        float _Complex work[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lwork = 2;
        int info = -1;

        cunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmlq_ accepts zero tau");
        ASSERT_EQ_FLT(crealf(c[0]), 1.0F, 1.0e-6F, "cunmlq_ leaves c(0,0) real part unchanged");
        ASSERT_EQ_FLT(cimagf(c[0]), 1.0F, 1.0e-6F, "cunmlq_ leaves c(0,0) imaginary part unchanged");
        ASSERT_EQ_FLT(crealf(c[2]), 2.0F, 1.0e-6F, "cunmlq_ leaves c(0,1) real part unchanged");
        ASSERT_EQ_FLT(cimagf(c[2]), -2.0F, 1.0e-6F, "cunmlq_ leaves c(0,1) imaginary part unchanged");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float _Complex a[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lda = 1;
        float _Complex tau[1] = {(2.0F + 0.0F * _Complex_I)};
        float _Complex c[4] = {(1.0F + 1.0F * _Complex_I), (3.0F + 0.0F * _Complex_I), (2.0F - 2.0F * _Complex_I),
                               (4.0F + 1.0F * _Complex_I)};
        int ldc = 2;
        float _Complex work[2] = {(0.0F + 0.0F * _Complex_I), (0.0F + 0.0F * _Complex_I)};
        int lwork = 2;
        int info = -1;

        cunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmlq_ applies a reflector from the left");
        ASSERT_EQ_FLT(crealf(c[0]), -1.0F, 1.0e-6F, "cunmlq_ flips c(0,0) real part");
        ASSERT_EQ_FLT(cimagf(c[0]), -1.0F, 1.0e-6F, "cunmlq_ flips c(0,0) imaginary part");
        ASSERT_EQ_FLT(crealf(c[2]), -2.0F, 1.0e-6F, "cunmlq_ flips c(0,1) real part");
        ASSERT_EQ_FLT(cimagf(c[2]), 2.0F, 1.0e-6F, "cunmlq_ flips c(0,1) imaginary part");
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
        float _Complex a[6] = {
            0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I,
            1.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I,
            0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I,
        };
        float _Complex tau[2] = {1.0F + 0.0F * _Complex_I, 0.4F + 0.0F * _Complex_I};
        float _Complex c[6] = {
            1.0F + 1.0F * _Complex_I, 3.0F - 1.0F * _Complex_I, 5.0F + 2.0F * _Complex_I,
            2.0F - 0.5F * _Complex_I, 4.0F + 0.25F * _Complex_I, 6.0F - 2.0F * _Complex_I,
        };
        float _Complex expected[6];
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        const float first_tail[2] = {1.0F, 0.0F};
        const float second_tail[1] = {2.0F};

        memcpy(expected, c, sizeof(c));

        cunmlq_apply_expected_left_reflector(0, m, n, tau[0], first_tail, expected, ldc);
        cunmlq_apply_expected_left_reflector(1, m, n, tau[1], second_tail, expected, ldc);

        cunmlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cunmlq_ multiple-reflector info");
        for (int index = 0; index < 6; ++index) {
            assert_complex_close_f(c[index], expected[index], 1.0e-6f, "cunmlq_ multiple-reflector entry");
        }
    }
}

int main(void) {
    srand(42);
    test_cunmlq_basic();
    print_test_summary("cunmlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
