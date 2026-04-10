/* Tests for dstegr_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void dstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                    int *iwork, int *liwork, int *info);

static void assert_column_normalized(const double *z, int n, int ldz, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        const double value = z[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 1.0E-12, message);
}

static void assert_columns_orthogonal(const double *z, int n, int ldz, int left_col, int right_col, const char *label) {
    double dot = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        dot += z[row + (left_col * ldz)] * z[row + (right_col * ldz)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    ASSERT_EQ_DBL(dot, 0.0, 1.0E-12, message);
}

static void assert_tridiagonal_residual(const double *d, const double *e, int n, const double *z, int ldz, int column,
                                        double eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        double accum = d[row] * z[row + (column * ldz)];
        char message[128];

        if (row > 0) {
            accum += e[row - 1] * z[(row - 1) + (column * ldz)];
        }
        if (row + 1 < n) {
            accum += e[row] * z[(row + 1) + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(accum, eigenvalue * z[row + (column * ldz)], 1.0E-12, message);
    }
}

static void test_dstegr_basic(void) {
    TEST_SUITE("dstegr_ basic");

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
        double z[4] = {0.0};
        int ldz = 2;
        int isuppz[4] = {0};
        double work[36] = {0.0};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dstegr rejects invalid jobz");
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

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -2, "dstegr rejects invalid range");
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

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -3, "dstegr rejects negative n");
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
        double z[2] = {0.0};
        int ldz = 1;
        int isuppz[4] = {0};
        double work[36] = {0.0};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -14, "dstegr validates ldz");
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
        double z[9] = {0.0};
        int ldz = 3;
        int isuppz[6] = {0};
        double work[1] = {0.0};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstegr workspace query info");
        ASSERT_EQ_DBL(work[0], 54.0, 1.0E-12, "dstegr workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 30, "dstegr workspace query liwork");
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

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstegr n=0 info");
        ASSERT_EQ_INT(m, 0, "dstegr n=0 m");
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
        double z[9] = {0.0};
        int ldz = 3;
        int isuppz[6] = {0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstegr full spectrum info");
        ASSERT_EQ_INT(m, 3, "dstegr full spectrum count");
        ASSERT_EQ_DBL(w[0], 1.0, 1.0E-12, "dstegr full spectrum eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dstegr full spectrum eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dstegr full spectrum eigenvalue 2");
        ASSERT_EQ_INT(isuppz[0], 1, "dstegr full spectrum support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "dstegr full spectrum support 0 end");
        ASSERT_EQ_INT(isuppz[2], 1, "dstegr full spectrum support 1 start");
        ASSERT_EQ_INT(isuppz[3], 2, "dstegr full spectrum support 1 end");
        ASSERT_EQ_INT(isuppz[4], 3, "dstegr full spectrum support 2 start");
        ASSERT_EQ_INT(isuppz[5], 3, "dstegr full spectrum support 2 end");
        assert_column_normalized(z, n, ldz, 0, "dstegr full spectrum");
        assert_column_normalized(z, n, ldz, 1, "dstegr full spectrum");
        assert_column_normalized(z, n, ldz, 2, "dstegr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstegr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "dstegr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "dstegr full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "dstegr full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "dstegr full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "dstegr full spectrum");
        ASSERT_EQ_DBL(z[8], 1.0, 1.0E-12, "dstegr singleton support value");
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

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstegr range V info");
        ASSERT_EQ_INT(m, 1, "dstegr range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "dstegr range V eigenvalue");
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
        double z[6] = {0.0};
        int ldz = 3;
        int isuppz[4] = {0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstegr range I info");
        ASSERT_EQ_INT(m, 2, "dstegr range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "dstegr range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 1.0E-12, "dstegr range I eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "dstegr range I support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "dstegr range I support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "dstegr range I support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "dstegr range I support 1 end");
        assert_column_normalized(z, n, ldz, 0, "dstegr range I");
        assert_column_normalized(z, n, ldz, 1, "dstegr range I");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstegr range I");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "dstegr range I");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "dstegr range I");
        ASSERT_EQ_DBL(z[2], 0.0, 1.0E-12, "dstegr range I first vector zero outside block");
        ASSERT_EQ_DBL(z[5], 1.0, 1.0E-12, "dstegr range I singleton value");
    }
}

int main(void) {
    srand(42);
    test_dstegr_basic();
    print_test_summary("dstegr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
