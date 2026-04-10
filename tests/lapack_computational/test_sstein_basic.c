/* Tests for sstein_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void sstein_(const int *n, const float *d, const float *e, const int *m, float *w, const int *iblock,
                    const int *isplit, float *z, const int *ldz, float *work, int *iwork, int *ifail, int *info);

static void assert_column_normalized(const float *z, int n, int ldz, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        const float value = z[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 1.0E-4F, message);
}

static void assert_columns_orthogonal(const float *z, int n, int ldz, int left_col, int right_col, const char *label) {
    float dot = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        dot += z[row + (left_col * ldz)] * z[row + (right_col * ldz)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    ASSERT_EQ_FLT(dot, 0.0F, 1.0E-4F, message);
}

static void assert_tridiagonal_residual(const float *d, const float *e, int n, const float *z, int ldz, int column,
                                        float eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        float accum = d[row] * z[row + (column * ldz)];
        char message[128];

        if (row > 0) {
            accum += e[row - 1] * z[(row - 1) + (column * ldz)];
        }
        if (row + 1 < n) {
            accum += e[row] * z[(row + 1) + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_FLT(accum, eigenvalue * z[row + (column * ldz)], 1.5E-4F, message);
    }
}

static void test_sstein_basic(void) {
    TEST_SUITE("sstein_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        int m = 0;
        float w[1] = {0.0F};
        int iblock[1] = {0};
        int isplit[1] = {0};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "sstein_ rejects negative n");
    }

    TEST_CASE("Invalid m returns argument error");
    {
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        int m = 3;
        float w[2] = {1.0F, 3.0F};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        float z[6] = {0.0F};
        int ldz = 2;
        float work[10] = {0.0F};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -4, "sstein_ validates m");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        int m = 2;
        float w[2] = {1.0F, 3.0F};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        float z[2] = {0.0F, 0.0F};
        int ldz = 1;
        float work[10] = {0.0F};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "sstein_ validates ldz");
    }

    TEST_CASE("Decreasing block indices return argument error");
    {
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        int m = 2;
        float w[2] = {3.0F, 5.0F};
        int iblock[2] = {2, 1};
        int isplit[3] = {2, 3, 0};
        float z[6] = {0.0F};
        int ldz = 3;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -6, "sstein_ rejects decreasing block indices");
    }

    TEST_CASE("Decreasing eigenvalues within block return argument error");
    {
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        int m = 2;
        float w[2] = {3.0F, 1.0F};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[10] = {0.0F};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -6, "sstein_ rejects decreasing eigenvalues within a block");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        int m = 0;
        float w[1] = {789.0F};
        int iblock[1] = {0};
        int isplit[1] = {0};
        float z[1] = {10.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int ifail[1] = {7};
        int info = -3;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "sstein_ n=0 info");
    }

    TEST_CASE("Computes orthonormal eigenvectors for block ordered spectrum");
    {
        const int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        int m = 3;
        float w[3] = {1.0F, 3.0F, 5.0F};
        int iblock[3] = {1, 1, 2};
        int isplit[3] = {2, 3, 0};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[3] = {0, 0, 0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "sstein_ full spectrum info");
        ASSERT_EQ_INT(ifail[0], 0, "sstein_ full spectrum ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "sstein_ full spectrum ifail 1");
        ASSERT_EQ_INT(ifail[2], 0, "sstein_ full spectrum ifail 2");

        assert_column_normalized(z, n, ldz, 0, "sstein_ full spectrum");
        assert_column_normalized(z, n, ldz, 1, "sstein_ full spectrum");
        assert_column_normalized(z, n, ldz, 2, "sstein_ full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstein_ full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "sstein_ full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "sstein_ full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstein_ full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstein_ full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "sstein_ full spectrum");
        ASSERT_EQ_FLT(z[2], 0.0F, 1.0E-5F, "sstein_ block 1 vector has zero third row");
        ASSERT_EQ_FLT(z[5], 0.0F, 1.0E-5F, "sstein_ block 1 second vector has zero third row");
        ASSERT_EQ_FLT(fabsf(z[8]), 1.0F, 1.0E-5F, "sstein_ singleton block magnitude");
    }

    TEST_CASE("Computes selected eigenvectors across split blocks");
    {
        const int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        int m = 2;
        float w[2] = {3.0F, 5.0F};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        float z[6] = {0.0F};
        int ldz = 3;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "sstein_ split selection info");
        ASSERT_EQ_INT(ifail[0], 0, "sstein_ split selection ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "sstein_ split selection ifail 1");

        assert_column_normalized(z, n, ldz, 0, "sstein_ split selection");
        assert_column_normalized(z, n, ldz, 1, "sstein_ split selection");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstein_ split selection");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstein_ split selection");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstein_ split selection");
        ASSERT_EQ_FLT(z[2], 0.0F, 1.0E-5F, "sstein_ split first vector zero outside its block");
        ASSERT_EQ_FLT(z[3], 0.0F, 1.0E-5F, "sstein_ singleton block first row zero");
        ASSERT_EQ_FLT(z[4], 0.0F, 1.0E-5F, "sstein_ singleton block second row zero");
        ASSERT_EQ_FLT(fabsf(z[5]), 1.0F, 1.0E-5F, "sstein_ singleton block third row magnitude");
    }
}

int main(void) {
    srand(42);
    test_sstein_basic();
    print_test_summary("sstein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
