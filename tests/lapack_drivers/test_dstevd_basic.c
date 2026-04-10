/* Tests for dstevd_ */
#include "../test_common.h"

#include <stdio.h>

extern void dstevd_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *lwork, int *iwork,
                    int *liwork, int *info);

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

static void test_dstevd_basic(void) {
    TEST_SUITE("dstevd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dstevd rejects invalid jobz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char jobz = 'N';
        int n = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "dstevd rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double z[2] = {0.0};
        int ldz = 1;
        double work[24] = {0.0};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -6, "dstevd validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[1] = {0.0};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstevd workspace query info");
        ASSERT_EQ_DBL(work[0], 54.0, 1.0E-12, "dstevd workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 24, "dstevd workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        int n = 0;
        double d[1] = {123.0};
        double e[1] = {456.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -9;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstevd n=0 info");
    }

    TEST_CASE("Jobz N returns sorted eigenvalues");
    {
        char jobz = 'N';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstevd eigenvalue-only info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "dstevd eigenvalue-only eigenvalue 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dstevd eigenvalue-only eigenvalue 1");
    }

    TEST_CASE("Jobz V returns full orthonormal eigenbasis");
    {
        char jobz = 'V';
        int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[24] = {0};
        int liwork = 24;
        int info = 0;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstevd eigenvectors info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "dstevd eigenvectors eigenvalue 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dstevd eigenvectors eigenvalue 1");
        ASSERT_EQ_DBL(d[2], 5.0, 1.0E-12, "dstevd eigenvectors eigenvalue 2");
        assert_column_normalized(z, n, ldz, 0, "dstevd eigenvectors");
        assert_column_normalized(z, n, ldz, 1, "dstevd eigenvectors");
        assert_column_normalized(z, n, ldz, 2, "dstevd eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstevd eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "dstevd eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "dstevd eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "dstevd eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "dstevd eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, d[2], "dstevd eigenvectors");
    }
}

int main(void) {
    srand(42);
    test_dstevd_basic();
    print_test_summary("dstevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
