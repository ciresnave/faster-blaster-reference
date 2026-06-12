/* Additional dedicated tests for zstein_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <math.h>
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

static void test_zstein_basic_v2(void) {
    TEST_SUITE("zstein_ basic v2");

    TEST_CASE("Detects decreasing eigenvalue subset within a block");
    {
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        int m = 2;
        const double w[2] = {3.0, 1.0};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double work[10] = {0.0};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -6, "zstein detects decreasing eigenvalue subset");
    }

    TEST_CASE("Non-unit padded layout returns index subset eigenvectors");
    {
        int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        int m = 2;
        const double w[2] = {3.0, 5.0};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        double _Complex z[10];
        const double _Complex pad = -77.0 + (13.0 * _Complex_I);
        int ldz = 5;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zstein non-unit subset info");
        ASSERT_EQ_INT(ifail[0], 0, "zstein non-unit subset ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "zstein non-unit subset ifail 1");
        assert_complex_column_normalized(z, n, ldz, 0, "zstein non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 1, "zstein non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstein non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "zstein non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "zstein non-unit subset");
        ASSERT_EQ_DBL(__real__ z[2], 0.0, 1.0E-12, "zstein non-unit subset first vector zero outside first block real");
        ASSERT_EQ_DBL(__imag__ z[2], 0.0, 1.0E-12, "zstein non-unit subset first vector zero outside first block imag");
        ASSERT_EQ_DBL(__real__ z[5], 0.0, 1.0E-12, "zstein non-unit subset singleton block first row zero real");
        ASSERT_EQ_DBL(__imag__ z[5], 0.0, 1.0E-12, "zstein non-unit subset singleton block first row zero imag");
        ASSERT_EQ_DBL(__real__ z[6], 0.0, 1.0E-12, "zstein non-unit subset singleton block second row zero real");
        ASSERT_EQ_DBL(__imag__ z[6], 0.0, 1.0E-12, "zstein non-unit subset singleton block second row zero imag");
        ASSERT_EQ_DBL(__imag__ z[7], 0.0, 1.0E-12, "zstein non-unit subset singleton block imag is zero");
        ASSERT_EQ_DBL(fabs(__real__ z[7]), 1.0, 1.0E-12, "zstein non-unit subset singleton block magnitude");
    }
}

int main(void) {
    srand(42);
    test_zstein_basic_v2();
    print_test_summary("zstein_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
