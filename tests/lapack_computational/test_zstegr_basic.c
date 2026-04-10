/* Tests for zstegr_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void zstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz, double *work,
                    int *lwork, int *iwork, int *liwork, int *info);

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

static void test_zstegr_basic(void) {
    TEST_SUITE("zstegr_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char range = 'A';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        int isuppz[4] = {0};
        double work[36] = {0.0};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -1, "zstegr rejects invalid jobz");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double work[36] = {0.0};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -2, "zstegr rejects invalid range");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char jobz = 'N';
        char range = 'A';
        int n = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -3, "zstegr rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double _Complex z[2] = {0.0};
        int ldz = 1;
        int isuppz[4] = {0};
        double work[36] = {0.0};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -14, "zstegr validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0.0};
        int ldz = 3;
        int isuppz[6] = {0};
        double work[1] = {0.0};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstegr workspace query info");
        ASSERT_EQ_DBL(work[0], 54.0, 1.0E-12, "zstegr workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 30, "zstegr workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        int n = 0;
        double d[1] = {123.0};
        double e[1] = {456.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = -1;
        double w[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -9;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstegr n=0 info");
        ASSERT_EQ_INT(m, 0, "zstegr n=0 m");
    }

    TEST_CASE("Range A with vectors returns full orthonormal spectrum and support");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0.0};
        int ldz = 3;
        int isuppz[6] = {0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstegr full spectrum info");
        ASSERT_EQ_INT(m, 3, "zstegr full spectrum count");
        ASSERT_EQ_DBL(w[0], 1.0, 1.0E-12, "zstegr full spectrum eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "zstegr full spectrum eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "zstegr full spectrum eigenvalue 2");
        ASSERT_EQ_INT(isuppz[0], 1, "zstegr full spectrum support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "zstegr full spectrum support 0 end");
        ASSERT_EQ_INT(isuppz[2], 1, "zstegr full spectrum support 1 start");
        ASSERT_EQ_INT(isuppz[3], 2, "zstegr full spectrum support 1 end");
        ASSERT_EQ_INT(isuppz[4], 3, "zstegr full spectrum support 2 start");
        ASSERT_EQ_INT(isuppz[5], 3, "zstegr full spectrum support 2 end");
        assert_complex_column_normalized(z, n, ldz, 0, "zstegr full spectrum");
        assert_complex_column_normalized(z, n, ldz, 1, "zstegr full spectrum");
        assert_complex_column_normalized(z, n, ldz, 2, "zstegr full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstegr full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 2, "zstegr full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 1, 2, "zstegr full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "zstegr full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "zstegr full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "zstegr full spectrum");
        ASSERT_EQ_DBL(__imag__ z[8], 0.0, 1.0E-12, "zstegr singleton support imag is zero");
    }

    TEST_CASE("Range V with no vectors selects eigenvalues by interval");
    {
        char jobz = 'N';
        char range = 'V';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 1.5;
        double vu = 4.5;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstegr range V info");
        ASSERT_EQ_INT(m, 1, "zstegr range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "zstegr range V eigenvalue");
    }

    TEST_CASE("Range I with vectors selects requested eigenpairs across blocks");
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
        double w[3] = {0.0};
        double _Complex z[6] = {0.0};
        int ldz = 3;
        int isuppz[4] = {0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstegr range I info");
        ASSERT_EQ_INT(m, 2, "zstegr range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "zstegr range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 1.0E-12, "zstegr range I eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "zstegr range I support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "zstegr range I support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "zstegr range I support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "zstegr range I support 1 end");
        assert_complex_column_normalized(z, n, ldz, 0, "zstegr range I");
        assert_complex_column_normalized(z, n, ldz, 1, "zstegr range I");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstegr range I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "zstegr range I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "zstegr range I");
        ASSERT_EQ_DBL(__real__ z[2], 0.0, 1.0E-12, "zstegr range I first vector zero outside block real");
        ASSERT_EQ_DBL(__imag__ z[5], 0.0, 1.0E-12, "zstegr range I singleton imag is zero");
    }
}

int main(void) {
    srand(42);
    test_zstegr_basic();
    print_test_summary("zstegr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
