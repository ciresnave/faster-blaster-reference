/* Tests for zstein_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void zstein_(int *n, const double *d, const double *e, int *m, const double *w, const int *iblock,
                    const int *isplit, double _Complex *z, int *ldz, double *work, int *iwork, int *ifail, int *info);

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

static void test_zstein_basic(void) {
    TEST_SUITE("zstein_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        int n = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        int m = 0;
        double w[1] = {0.0};
        int iblock[1] = {0};
        int isplit[1] = {0};
        double _Complex z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = 0;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "zstein_ rejects negative n");
    }

    TEST_CASE("Invalid m returns argument error");
    {
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        int m = 3;
        double w[2] = {1.0, 3.0};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        double _Complex z[6] = {0.0};
        int ldz = 2;
        double work[10] = {0.0};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -4, "zstein_ validates m");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        int m = 2;
        double w[2] = {1.0, 3.0};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        double _Complex z[2] = {0.0};
        int ldz = 1;
        double work[10] = {0.0};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "zstein_ validates ldz");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        int n = 0;
        double d[1] = {123.0};
        double e[1] = {456.0};
        int m = 0;
        double w[1] = {789.0};
        int iblock[1] = {0};
        int isplit[1] = {0};
        double _Complex z[1] = {10.0};
        int ldz = 1;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int ifail[1] = {7};
        int info = -3;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zstein_ n=0 info");
    }

    TEST_CASE("Computes orthonormal complex eigenvectors for block ordered spectrum");
    {
        int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        int m = 3;
        double w[3] = {1.0, 3.0, 5.0};
        int iblock[3] = {1, 1, 2};
        int isplit[3] = {2, 3, 0};
        double _Complex z[9] = {0.0};
        int ldz = 3;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[3] = {0, 0, 0};
        int info = 0;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zstein_ full spectrum info");
        ASSERT_EQ_INT(ifail[0], 0, "zstein_ full spectrum ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "zstein_ full spectrum ifail 1");
        ASSERT_EQ_INT(ifail[2], 0, "zstein_ full spectrum ifail 2");

        assert_complex_column_normalized(z, n, ldz, 0, "zstein_ full spectrum");
        assert_complex_column_normalized(z, n, ldz, 1, "zstein_ full spectrum");
        assert_complex_column_normalized(z, n, ldz, 2, "zstein_ full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstein_ full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 2, "zstein_ full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 1, 2, "zstein_ full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "zstein_ full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "zstein_ full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "zstein_ full spectrum");
        ASSERT_EQ_DBL(__real__ z[2], 0.0, 1.0E-12, "zstein_ block 1 vector has zero third row real");
        ASSERT_EQ_DBL(__imag__ z[2], 0.0, 1.0E-12, "zstein_ block 1 vector has zero third row imag");
        ASSERT_EQ_DBL(__imag__ z[8], 0.0, 1.0E-12, "zstein_ singleton block imag is zero");
        ASSERT_EQ_DBL(fabs(__real__ z[8]), 1.0, 1.0E-12, "zstein_ singleton block magnitude");
    }

    TEST_CASE("Computes selected complex eigenvectors across split blocks");
    {
        int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        int m = 2;
        double w[2] = {3.0, 5.0};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        double _Complex z[6] = {0.0};
        int ldz = 3;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zstein_ split selection info");
        ASSERT_EQ_INT(ifail[0], 0, "zstein_ split selection ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "zstein_ split selection ifail 1");

        assert_complex_column_normalized(z, n, ldz, 0, "zstein_ split selection");
        assert_complex_column_normalized(z, n, ldz, 1, "zstein_ split selection");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstein_ split selection");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "zstein_ split selection");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "zstein_ split selection");
        ASSERT_EQ_DBL(__real__ z[2], 0.0, 1.0E-12, "zstein_ split first vector zero outside its block real");
        ASSERT_EQ_DBL(__imag__ z[2], 0.0, 1.0E-12, "zstein_ split first vector zero outside its block imag");
        ASSERT_EQ_DBL(__real__ z[3], 0.0, 1.0E-12, "zstein_ singleton block first row zero");
        ASSERT_EQ_DBL(__imag__ z[5], 0.0, 1.0E-12, "zstein_ singleton block imag is zero");
        ASSERT_EQ_DBL(fabs(__real__ z[5]), 1.0, 1.0E-12, "zstein_ singleton block third row magnitude");
    }
}

int main(void) {
    srand(42);
    test_zstein_basic();
    print_test_summary("zstein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
