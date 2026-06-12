/* Additional dedicated tests for zstedc_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <stdio.h>

static void assert_complex_column_normalized(const double _Complex *z, int n, int ldz, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        const double real = __real__ z[row + (column * ldz)];
        const double imag = __imag__ z[row + (column * ldz)];
        norm_sq += (real * real) + (imag * imag);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 1.0E-12, message);
}

static void assert_complex_columns_orthogonal(const double _Complex *z, int n, int ldz, int left_col, int right_col,
                                              const char *label) {
    double dot_real = 0.0;
    double dot_imag = 0.0;
    char message_real[128];
    char message_imag[128];

    for (int row = 0; row < n; row++) {
        const double left_real = __real__ z[row + (left_col * ldz)];
        const double left_imag = __imag__ z[row + (left_col * ldz)];
        const double right_real = __real__ z[row + (right_col * ldz)];
        const double right_imag = __imag__ z[row + (right_col * ldz)];

        dot_real += (left_real * right_real) + (left_imag * right_imag);
        dot_imag += (left_real * right_imag) - (left_imag * right_real);
    }

    snprintf(message_real, sizeof(message_real), "%s columns %d and %d orthogonal real", label, left_col, right_col);
    snprintf(message_imag, sizeof(message_imag), "%s columns %d and %d orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_DBL(dot_real, 0.0, 1.0E-12, message_real);
    ASSERT_EQ_DBL(dot_imag, 0.0, 1.0E-12, message_imag);
}

static void assert_complex_tridiagonal_residual(const double *d, const double *e, int n, const double _Complex *z,
                                                int ldz, int column, double eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        double accum_real = d[row] * (__real__ z[row + (column * ldz)]);
        double accum_imag = d[row] * (__imag__ z[row + (column * ldz)]);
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
        ASSERT_EQ_DBL(accum_real, eigenvalue * (__real__ z[row + (column * ldz)]), 1.0E-12, message_real);
        ASSERT_EQ_DBL(accum_imag, eigenvalue * (__imag__ z[row + (column * ldz)]), 1.0E-12, message_imag);
    }
}

static void assert_complex_rows_zero(const double _Complex *z, int ldz, int column, int row_begin, int row_end,
                                     const char *label) {
    for (int row = row_begin; row < row_end; row++) {
        char message_real[128];
        char message_imag[128];

        snprintf(message_real, sizeof(message_real), "%s column %d row %d outside block real", label, column, row);
        snprintf(message_imag, sizeof(message_imag), "%s column %d row %d outside block imag", label, column, row);
        ASSERT_EQ_DBL(__real__ z[row + (column * ldz)], 0.0, 1.0E-12, message_real);
        ASSERT_EQ_DBL(__imag__ z[row + (column * ldz)], 0.0, 1.0E-12, message_imag);
    }
}

static void assert_complex_padding_preserved(const double _Complex *z, int n, int ldz, double _Complex pad,
                                             const char *label) {
    for (int col = 0; col < n; col++) {
        for (int row = n; row < ldz; row++) {
            char message_real[128];
            char message_imag[128];

            snprintf(message_real, sizeof(message_real), "%s padding row %d col %d preserved real", label, row, col);
            snprintf(message_imag, sizeof(message_imag), "%s padding row %d col %d preserved imag", label, row, col);
            ASSERT_EQ_DBL(__real__ z[row + (col * ldz)], __real__ pad, 1.0E-12, message_real);
            ASSERT_EQ_DBL(__imag__ z[row + (col * ldz)], __imag__ pad, 1.0E-12, message_imag);
        }
    }
}

static void test_zstedc_basic_v2(void) {
    TEST_SUITE("zstedc_ basic v2");

    TEST_CASE("Detects too-small eigenvector workspace for split-block solve");
    {
        char compz = 'I';
        int n = 4;
        double d[4] = {2.0, 2.0, 5.0, 5.0};
        double e[3] = {1.0, 0.0, 1.0};
        double _Complex z[24] = {0.0};
        int ldz = 6;
        double _Complex work[15] = {0.0};
        int lwork = 15;
        double rwork[136] = {0.0};
        int lrwork = 136;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -8, "zstedc detects too-small eigenvector workspace");
    }

    TEST_CASE("Non-unit padded layout preserves split-block subset eigenvectors");
    {
        char compz = 'I';
        int n = 4;
        const double diag[4] = {2.0, 2.0, 5.0, 5.0};
        const double offdiag[3] = {1.0, 0.0, 1.0};
        double d[4] = {2.0, 2.0, 5.0, 5.0};
        double e[3] = {1.0, 0.0, 1.0};
        double _Complex z[24];
        const double _Complex pad = __builtin_complex(-77.0, 13.0);
        int ldz = 6;
        double _Complex work[16] = {0.0};
        int lwork = 16;
        double rwork[136] = {0.0};
        int lrwork = 136;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 24; idx++) {
            z[idx] = pad;
        }

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstedc non-unit subset info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "zstedc non-unit subset eigenvalue 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zstedc non-unit subset eigenvalue 1");
        ASSERT_EQ_DBL(d[2], 4.0, 1.0E-12, "zstedc non-unit subset eigenvalue 2");
        ASSERT_EQ_DBL(d[3], 6.0, 1.0E-12, "zstedc non-unit subset eigenvalue 3");
        assert_complex_column_normalized(z, n, ldz, 0, "zstedc non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 1, "zstedc non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 2, "zstedc non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 3, "zstedc non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstedc non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 2, 3, "zstedc non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 2, "zstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "zstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "zstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, d[2], "zstedc non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 3, d[3], "zstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 0, 2, 4, "zstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 1, 2, 4, "zstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 2, 0, 2, "zstedc non-unit subset");
        assert_complex_rows_zero(z, ldz, 3, 0, 2, "zstedc non-unit subset");
        assert_complex_padding_preserved(z, n, ldz, pad, "zstedc non-unit subset");
    }
}

int main(void) {
    srand(42);
    test_zstedc_basic_v2();
    print_test_summary("zstedc_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}