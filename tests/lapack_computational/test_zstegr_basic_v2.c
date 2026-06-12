/* Additional dedicated tests for zstegr_. */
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

static void test_zstegr_basic_v2(void) {
    TEST_SUITE("zstegr_ basic v2");

    TEST_CASE("Detects empty value subset beyond the spectrum");
    {
        char jobz = 'N';
        char range = 'V';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 5.25;
        double vu = 6.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = -1;
        double w[3] = {0.0, 0.0, 0.0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstegr empty value subset info");
        ASSERT_EQ_INT(m, 0, "zstegr empty value subset count");
    }

    TEST_CASE("Non-unit padded layout returns index subset eigenvectors");
    {
        char jobz = 'V';
        char range = 'I';
        int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0, 0.0, 0.0};
        double _Complex z[10];
        const double _Complex pad = __builtin_complex(-77.0, 13.0);
        int ldz = 5;
        int isuppz[4] = {0, 0, 0, 0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstegr non-unit subset info");
        ASSERT_EQ_INT(m, 2, "zstegr non-unit subset count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "zstegr non-unit subset eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 1.0E-12, "zstegr non-unit subset eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "zstegr non-unit subset support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "zstegr non-unit subset support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "zstegr non-unit subset support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "zstegr non-unit subset support 1 end");
        assert_complex_column_normalized(z, n, ldz, 0, "zstegr non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 1, "zstegr non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstegr non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "zstegr non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "zstegr non-unit subset");
    }
}

int main(void) {
    srand(42);
    test_zstegr_basic_v2();
    print_test_summary("zstegr_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
