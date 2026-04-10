/* Tests for dstedc_ */
#include "../test_common.h"

#include <stdio.h>

extern void dstedc_(const char *compz, const int *n, double *d, double *e, double *z, const int *ldz, double *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);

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

static void test_dstedc_basic(void) {
    TEST_SUITE("dstedc_ basic");

    TEST_CASE("Invalid compz returns argument error");
    {
        char compz = 'X';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[24] = {0.0};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dstedc rejects invalid compz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char compz = 'N';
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

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "dstedc rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char compz = 'I';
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

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -6, "dstedc validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char compz = 'I';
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

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstedc workspace query info");
        ASSERT_EQ_DBL(work[0], 54.0, 1.0E-12, "dstedc workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 24, "dstedc workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char compz = 'N';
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

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstedc n=0 info");
    }

    TEST_CASE("Compz N returns sorted eigenvalues");
    {
        char compz = 'N';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[24] = {0.0};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstedc eigenvalue-only info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "dstedc eigenvalue-only eigenvalue 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dstedc eigenvalue-only eigenvalue 1");
    }

    TEST_CASE("Compz I returns full orthonormal eigenbasis");
    {
        char compz = 'I';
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

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstedc eigenvectors info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "dstedc eigenvectors eigenvalue 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "dstedc eigenvectors eigenvalue 1");
        ASSERT_EQ_DBL(d[2], 5.0, 1.0E-12, "dstedc eigenvectors eigenvalue 2");
        assert_column_normalized(z, n, ldz, 0, "dstedc eigenvectors");
        assert_column_normalized(z, n, ldz, 1, "dstedc eigenvectors");
        assert_column_normalized(z, n, ldz, 2, "dstedc eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstedc eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "dstedc eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "dstedc eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "dstedc eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "dstedc eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, d[2], "dstedc eigenvectors");
    }
}

int main(void) {
    srand(42);
    test_dstedc_basic();
    print_test_summary("dstedc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
