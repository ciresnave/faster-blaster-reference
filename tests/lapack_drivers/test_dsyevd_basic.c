/* Tests for dsyevd_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void dsyevd_(const char *jobz, const char *uplo, const int *n, double *a, const int *lda, double *w,
                    double *work, const int *lwork, int *iwork, const int *liwork, int *info);

static void assert_column_normalized(const double *a, int n, int lda, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        const double value = a[row + (column * lda)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 1.0E-12, message);
}

static void assert_columns_orthogonal(const double *a, int n, int lda, int left_col, int right_col, const char *label) {
    double dot = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        dot += a[row + (left_col * lda)] * a[row + (right_col * lda)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    ASSERT_EQ_DBL(dot, 0.0, 1.0E-12, message);
}

static void assert_symmetric_residual(const double *original_a, int n, int lda, const double *vectors, int column,
                                      double eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        double accum = 0.0;
        char message[128];

        for (int col = 0; col < n; col++) {
            accum += original_a[row + (col * lda)] * vectors[col + (column * lda)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(accum, eigenvalue * vectors[row + (column * lda)], 1.0E-12, message);
    }
}

static void test_dsyevd_basic(void) {
    TEST_SUITE("dsyevd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 2;
        double w[2] = {0.0};
        double work[52] = {0.0};
        int lwork = 52;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dsyevd rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 2;
        double w[2] = {0.0};
        double work[52] = {0.0};
        int lwork = 52;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "dsyevd rejects invalid uplo");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 1;
        double w[2] = {0.0};
        double work[52] = {0.0};
        int lwork = 52;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -5, "dsyevd validates lda");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 2;
        double w[2] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -8, "dsyevd validates lwork");
    }

    TEST_CASE("Insufficient liwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        int lda = 2;
        double w[2] = {0.0};
        double work[52] = {0.0};
        int lwork = 52;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -10, "dsyevd validates liwork");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double w[3] = {0.0};
        double work[1] = {0.0};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsyevd workspace query info");
        ASSERT_EQ_DBL(work[0], 78.0, 1.0E-12, "dsyevd workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 30, "dsyevd workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        double a[1] = {123.0};
        int lda = 1;
        double w[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsyevd n=0 info");
    }

    TEST_CASE("Jobz N returns sorted eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double w[3] = {0.0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsyevd eigenvalues info");
        ASSERT_EQ_DBL(w[0], 1.0, 1.0E-12, "dsyevd eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dsyevd eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dsyevd eigenvalue 2");
    }

    TEST_CASE("Jobz V returns orthonormal eigenvectors from lower triangle input");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        const double original_a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        double a[9] = {2.0, 1.0, 0.0, 99.0, 2.0, 0.0, -7.0, 13.0, 5.0};
        int lda = 3;
        double w[3] = {0.0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsyevd vectors info");
        ASSERT_EQ_DBL(w[0], 1.0, 1.0E-12, "dsyevd vectors eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dsyevd vectors eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dsyevd vectors eigenvalue 2");
        assert_column_normalized(a, n, lda, 0, "dsyevd vectors");
        assert_column_normalized(a, n, lda, 1, "dsyevd vectors");
        assert_column_normalized(a, n, lda, 2, "dsyevd vectors");
        assert_columns_orthogonal(a, n, lda, 0, 1, "dsyevd vectors");
        assert_columns_orthogonal(a, n, lda, 0, 2, "dsyevd vectors");
        assert_columns_orthogonal(a, n, lda, 1, 2, "dsyevd vectors");
        assert_symmetric_residual(original_a, n, lda, a, 0, w[0], "dsyevd vectors");
        assert_symmetric_residual(original_a, n, lda, a, 1, w[1], "dsyevd vectors");
        assert_symmetric_residual(original_a, n, lda, a, 2, w[2], "dsyevd vectors");
    }
}

int main(void) {
    srand(42);
    test_dsyevd_basic();
    print_test_summary("dsyevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
