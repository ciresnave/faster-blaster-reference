/* Tests for dsyevx_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void dsyevx_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                    const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                    double *w, double *z, const int *ldz, double *work, const int *lwork, int *iwork, int *ifail,
                    int *info);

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

static void assert_symmetric_residual(const double *a, int n, int lda, const double *z, int ldz, int column,
                                      double eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        double accum = 0.0;
        char message[128];

        for (int col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * z[col + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(accum, eigenvalue * z[row + (column * ldz)], 1.0E-12, message);
    }
}

static void test_dsyevx_basic(void) {
    TEST_SUITE("dsyevx_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int ifail[2] = {0};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, -1, "dsyevx rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'X';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, -3, "dsyevx rejects invalid uplo");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, -6, "dsyevx validates lda");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[2] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int ifail[2] = {0};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, -15, "dsyevx validates ldz");
    }

    TEST_CASE("Workspace query returns recommended size");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[1] = {0.0};
        int lwork = -1;
        int iwork[1] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsyevx workspace query info");
        ASSERT_EQ_DBL(work[0], 78.0, 1.0E-12, "dsyevx workspace query lwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 0;
        double a[1] = {123.0};
        int lda = 1;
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
        int info = -1;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, 0, "dsyevx n=0 info");
        ASSERT_EQ_INT(m, 0, "dsyevx n=0 m");
    }

    TEST_CASE("Range A with vectors returns full orthonormal spectrum");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        const double original_a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsyevx full spectrum info");
        ASSERT_EQ_INT(m, 3, "dsyevx full spectrum count");
        ASSERT_EQ_DBL(w[0], 1.0, 1.0E-12, "dsyevx full spectrum eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dsyevx full spectrum eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dsyevx full spectrum eigenvalue 2");
        ASSERT_EQ_INT(ifail[0], 0, "dsyevx full spectrum ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "dsyevx full spectrum ifail 1");
        ASSERT_EQ_INT(ifail[2], 0, "dsyevx full spectrum ifail 2");
        assert_column_normalized(z, n, ldz, 0, "dsyevx full spectrum");
        assert_column_normalized(z, n, ldz, 1, "dsyevx full spectrum");
        assert_column_normalized(z, n, ldz, 2, "dsyevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dsyevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "dsyevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "dsyevx full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 0, w[0], "dsyevx full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 1, w[1], "dsyevx full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 2, w[2], "dsyevx full spectrum");
    }

    TEST_CASE("Range V without vectors returns subset");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double vl = 1.5;
        double vu = 4.5;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, 0, "dsyevx interval subset info");
        ASSERT_EQ_INT(m, 1, "dsyevx interval subset count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "dsyevx interval subset eigenvalue");
    }

    TEST_CASE("Range I with vectors returns indexed subset");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        const double original_a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsyevx indexed info");
        ASSERT_EQ_INT(m, 2, "dsyevx indexed count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "dsyevx indexed eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 1.0E-12, "dsyevx indexed eigenvalue 1");
        ASSERT_EQ_INT(ifail[0], 0, "dsyevx indexed ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "dsyevx indexed ifail 1");
        assert_column_normalized(z, n, ldz, 0, "dsyevx indexed");
        assert_column_normalized(z, n, ldz, 1, "dsyevx indexed");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dsyevx indexed");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 0, w[0], "dsyevx indexed");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 1, w[1], "dsyevx indexed");
    }
}

int main(void) {
    srand(42);
    test_dsyevx_basic();
    print_test_summary("dsyevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
