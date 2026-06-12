/* Additional dedicated tests for cstedc_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <stdio.h>

static void assert_complex_column_normalized(const float _Complex *z, int n, int ldz, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        const float real = __real__ z[row + (column * ldz)];
        const float imag = __imag__ z[row + (column * ldz)];
        norm_sq += (real * real) + (imag * imag);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 1.0E-4F, message);
}

static void assert_complex_columns_orthogonal(const float _Complex *z, int n, int ldz, int left_col, int right_col,
                                              const char *label) {
    float dot_real = 0.0F;
    float dot_imag = 0.0F;
    char message_real[128];
    char message_imag[128];

    for (int row = 0; row < n; row++) {
        const float left_real = __real__ z[row + (left_col * ldz)];
        const float left_imag = __imag__ z[row + (left_col * ldz)];
        const float right_real = __real__ z[row + (right_col * ldz)];
        const float right_imag = __imag__ z[row + (right_col * ldz)];

        dot_real += (left_real * right_real) + (left_imag * right_imag);
        dot_imag += (left_real * right_imag) - (left_imag * right_real);
    }

    snprintf(message_real, sizeof(message_real), "%s columns %d and %d orthogonal real", label, left_col, right_col);
    snprintf(message_imag, sizeof(message_imag), "%s columns %d and %d orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_FLT(dot_real, 0.0F, 1.0E-4F, message_real);
    ASSERT_EQ_FLT(dot_imag, 0.0F, 1.0E-4F, message_imag);
}

static void assert_complex_tridiagonal_residual(const float *d, const float *e, int n, const float _Complex *z, int ldz,
                                                int column, float eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        float accum_real = d[row] * (__real__ z[row + (column * ldz)]);
        float accum_imag = d[row] * (__imag__ z[row + (column * ldz)]);
        char message_real[128];
        char message_imag[128];

        if (row > 0) {
            accum_real += e[row - 1] * (__real__ z[(row - 1) + (column * ldz)]);
            accum_imag += e[row - 1] * (__imag__ z[(row - 1) + (column * ldz)]);
        }
        if (row + 1 < n) {
            accum_real += e[row] * (__real__ z[(row + 1) + (column * ldz)]);
            accum_imag += e[row] * (__imag__ z[(row + 1) + (column * ldz)]);
        }

        snprintf(message_real, sizeof(message_real), "%s residual real row %d col %d", label, row, column);
        snprintf(message_imag, sizeof(message_imag), "%s residual imag row %d col %d", label, row, column);
        ASSERT_EQ_FLT(accum_real, eigenvalue * (__real__ z[row + (column * ldz)]), 1.5E-4F, message_real);
        ASSERT_EQ_FLT(accum_imag, eigenvalue * (__imag__ z[row + (column * ldz)]), 1.5E-4F, message_imag);
    }
}

static void assert_complex_rows_zero(const float _Complex *z, int ldz, int column, int row_begin, int row_end,
                                     const char *label) {
    for (int row = row_begin; row < row_end; row++) {
        char message_real[128];
        char message_imag[128];

        snprintf(message_real, sizeof(message_real), "%s column %d row %d outside block real", label, column, row);
        snprintf(message_imag, sizeof(message_imag), "%s column %d row %d outside block imag", label, column, row);
        ASSERT_EQ_FLT(__real__ z[row + (column * ldz)], 0.0F, 1.0E-5F, message_real);
        ASSERT_EQ_FLT(__imag__ z[row + (column * ldz)], 0.0F, 1.0E-5F, message_imag);
    }
}

static void assert_complex_padding_preserved(const float _Complex *z, int n, int ldz, float _Complex pad,
                                             const char *label) {
    for (int col = 0; col < n; col++) {
        for (int row = n; row < ldz; row++) {
            char message_real[128];
            char message_imag[128];

            snprintf(message_real, sizeof(message_real), "%s padding row %d col %d preserved real", label, row, col);
            snprintf(message_imag, sizeof(message_imag), "%s padding row %d col %d preserved imag", label, row, col);
            ASSERT_EQ_FLT(__real__ z[row + (col * ldz)], __real__ pad, 1.0E-6F, message_real);
            ASSERT_EQ_FLT(__imag__ z[row + (col * ldz)], __imag__ pad, 1.0E-6F, message_imag);
        }
    }
}

static void test_cstedc_basic_v2(void) {
    TEST_SUITE("cstedc_ basic v2");

    TEST_CASE("Detects too-small eigenvector workspace for split-block solve");
    {
        char compz = 'I';
        int n = 4;
        float d[4] = {2.0F, 2.0F, 5.0F, 5.0F};
        float e[3] = {1.0F, 0.0F, 1.0F};
        float _Complex z[24] = {0.0F};
        int ldz = 6;
        float _Complex work[15] = {0.0F};
        int lwork = 15;
        float rwork[136] = {0.0F};
        int lrwork = 136;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -8, "cstedc detects too-small eigenvector workspace");
    }

    TEST_CASE("Non-unit padded layout preserves split-block subset eigenvectors");
    {
        char compz = 'I';
        int n = 4;
        const float diag[4] = {2.0F, 2.0F, 5.0F, 5.0F};
        const float offdiag[3] = {1.0F, 0.0F, 1.0F};
        float d[4] = {2.0F, 2.0F, 5.0F, 5.0F};
        float e[3] = {1.0F, 0.0F, 1.0F};
        float _Complex z[24];
        const float _Complex pad = __builtin_complex(-77.0F, 13.0F);
        int ldz = 6;
        float _Complex work[16] = {0.0F};
        int lwork = 16;
        float rwork[136] = {0.0F};
        int lrwork = 136;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 24; idx++) {
            z[idx] = pad;
        }

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstedc non-unit subset info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "cstedc non-unit subset eigenvalue 0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "cstedc non-unit subset eigenvalue 1");
        ASSERT_EQ_FLT(d[2], 4.0F, 1.0E-4F, "cstedc non-unit subset eigenvalue 2");
        ASSERT_EQ_FLT(d[3], 6.0F, 1.0E-4F, "cstedc non-unit subset eigenvalue 3");
        assert_complex_column_normalized(z, n, ldz, 0, "cstedc non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 1, "cstedc non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 2, "cstedc non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 3, "cstedc non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstedc non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 2, 3, "cstedc non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 2, "cstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "cstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "cstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, d[2], "cstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 3, d[3], "cstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 0, 2, 4, "cstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 1, 2, 4, "cstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 2, 0, 2, "cstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 3, 0, 2, "cstedc non-unit subset");
        assert_complex_padding_preserved(z, n, ldz, pad, "cstedc non-unit subset");
    }
}

int main(void) {
    srand(42);
    test_cstedc_basic_v2();
    print_test_summary("cstedc_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}