/* Tests for dstein_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void dstein_(const int *n, const double *d, const double *e, const int *m, double *w, const int *iblock,
                    const int *isplit, double *z, const int *ldz, double *work, int *iwork, int *ifail, int *info);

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

static void test_dstein_basic(void) {
    TEST_SUITE("dstein_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        int n = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        int m = 0;
        double w[1] = {0.0};
        int iblock[1] = {0};
        int isplit[1] = {0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "dstein_ rejects negative n");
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
        double z[6] = {0.0};
        int ldz = 2;
        double work[10] = {0.0};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -4, "dstein_ validates m");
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
        double z[2] = {0.0, 0.0};
        int ldz = 1;
        double work[10] = {0.0};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "dstein_ validates ldz");
    }

    TEST_CASE("Decreasing block indices return argument error");
    {
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        int m = 2;
        double w[2] = {3.0, 5.0};
        int iblock[2] = {2, 1};
        int isplit[3] = {2, 3, 0};
        double z[6] = {0.0};
        int ldz = 3;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -6, "dstein_ rejects decreasing block indices");
    }

    TEST_CASE("Decreasing eigenvalues within block return argument error");
    {
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        int m = 2;
        double w[2] = {3.0, 1.0};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[10] = {0.0};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -6, "dstein_ rejects decreasing eigenvalues within a block");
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
        double z[1] = {10.0};
        int ldz = 1;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int ifail[1] = {7};
        int info = -3;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dstein_ n=0 info");
    }

    TEST_CASE("Computes orthonormal eigenvectors for block ordered spectrum");
    {
        const int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        int m = 3;
        double w[3] = {1.0, 3.0, 5.0};
        int iblock[3] = {1, 1, 2};
        int isplit[3] = {2, 3, 0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[3] = {0, 0, 0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dstein_ full spectrum info");
        ASSERT_EQ_INT(ifail[0], 0, "dstein_ full spectrum ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "dstein_ full spectrum ifail 1");
        ASSERT_EQ_INT(ifail[2], 0, "dstein_ full spectrum ifail 2");

        assert_column_normalized(z, n, ldz, 0, "dstein_ full spectrum");
        assert_column_normalized(z, n, ldz, 1, "dstein_ full spectrum");
        assert_column_normalized(z, n, ldz, 2, "dstein_ full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstein_ full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "dstein_ full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "dstein_ full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "dstein_ full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "dstein_ full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "dstein_ full spectrum");
        ASSERT_EQ_DBL(z[2], 0.0, 1.0E-12, "dstein_ block 1 vector has zero third row");
        ASSERT_EQ_DBL(z[5], 0.0, 1.0E-12, "dstein_ block 1 second vector has zero third row");
        ASSERT_EQ_DBL(fabs(z[8]), 1.0, 1.0E-12, "dstein_ singleton block magnitude");
    }

    TEST_CASE("Computes selected eigenvectors across split blocks");
    {
        const int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        int m = 2;
        double w[2] = {3.0, 5.0};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        double z[6] = {0.0};
        int ldz = 3;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dstein_ split selection info");
        ASSERT_EQ_INT(ifail[0], 0, "dstein_ split selection ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "dstein_ split selection ifail 1");

        assert_column_normalized(z, n, ldz, 0, "dstein_ split selection");
        assert_column_normalized(z, n, ldz, 1, "dstein_ split selection");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstein_ split selection");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "dstein_ split selection");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "dstein_ split selection");
        ASSERT_EQ_DBL(z[2], 0.0, 1.0E-12, "dstein_ split first vector zero outside its block");
        ASSERT_EQ_DBL(z[3], 0.0, 1.0E-12, "dstein_ singleton block first row zero");
        ASSERT_EQ_DBL(z[4], 0.0, 1.0E-12, "dstein_ singleton block second row zero");
        ASSERT_EQ_DBL(fabs(z[5]), 1.0, 1.0E-12, "dstein_ singleton block third row magnitude");
    }
}

int main(void) {
    srand(42);
    test_dstein_basic();
    print_test_summary("dstein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
