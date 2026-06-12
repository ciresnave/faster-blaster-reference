#include "../test_common.h"

#include <stddef.h>

extern void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b, int *ldb,
                    double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);

static void multiply_symmetric_vector(const double *a, int n, int lda, const double *vector, double *result) {
    int row;

    for (row = 0; row < n; row++) {
        double accum = 0.0;
        int col;

        for (col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void assert_b_column_normalized(const double *b, int n, int ldb, const double *vectors, int ldv, int column,
                                       const char *label) {
    double b_times_v[3] = {0.0};
    double inner = 0.0;
    char message[128];
    int row;

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += vectors[row + (column * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s column %d B-normalized", label, column);
    ASSERT_EQ_DBL(inner, 1.0, 4.0E-10, message);
}

static void assert_b_columns_orthogonal(const double *b, int n, int ldb, const double *vectors, int ldv, int left_col,
                                        int right_col, const char *label) {
    double b_times_v[3] = {0.0};
    double inner = 0.0;
    char message[128];
    int row;

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += vectors[row + (left_col * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d B-orthogonal", label, left_col, right_col);
    ASSERT_EQ_DBL(inner, 0.0, 4.0E-10, message);
}

static void assert_generalized_residual(const double *a, const double *b, int n, int lda, const double *vectors,
                                        int ldv, int column, double eigenvalue, const char *label) {
    double a_times_v[3] = {0.0};
    double b_times_v[3] = {0.0};
    int row;

    multiply_symmetric_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    multiply_symmetric_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        char message[128];
        double residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(residual, 0.0, 5.0E-10, message);
    }
}

static void test_dsygvd_basic(void) {
    TEST_SUITE("dsygvd_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double b[4] = {1.0, 0.0, 0.0, 1.0};
        int ldb = 2;
        double w[2] = {0.0};
        double work[32] = {0.0};
        int lwork = 32;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        dsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dsygvd invalid itype");
    }

    TEST_CASE("Insufficient work returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double w[3] = {0.0};
        double work[8] = {0.0};
        int lwork = 8;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        dsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -11, "dsygvd insufficient work");
    }

    TEST_CASE("Workspace query reports the minimum sizes and exact-size execution succeeds");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double a_query[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b_query[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double w[3] = {0.0};
        double work_query[1] = {0.0};
        int lwork = -1;
        int iwork_query[1] = {0};
        int liwork = -1;
        int info = -1;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double work[9] = {0.0};
        int iwork[1] = {0};

        dsygvd_(&itype, &jobz, &uplo, &n, a_query, &lda, b_query, &ldb, w, work_query, &lwork, iwork_query, &liwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dsygvd workspace query info");
        ASSERT_EQ_DBL(work_query[0], 9.0, 0.0, "dsygvd workspace query reports minimal work");
        ASSERT_EQ_INT(iwork_query[0], 1, "dsygvd workspace query reports minimal iwork");

        lwork = (int)work_query[0];
        liwork = iwork_query[0];
        dsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsygvd exact-work execution info");
        ASSERT_EQ_DBL(w[0], 2.0, 4.0E-10, "dsygvd exact-work eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 4.0E-10, "dsygvd exact-work eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 4.0E-10, "dsygvd exact-work eigenvalue 2");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double w[3] = {0.0};
        double work[64] = {0.0};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        dsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsygvd eigenvalue solve info");
        ASSERT_EQ_DBL(w[0], 2.0, 4.0E-10, "dsygvd eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 4.0E-10, "dsygvd eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 4.0E-10, "dsygvd eigenvalue 2");
    }

    TEST_CASE("Eigenvectors are B-orthonormal and satisfy the generalized residual");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        double original_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        double original_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double w[3] = {0.0};
        double work[64] = {0.0};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        dsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsygvd vector solve info");
        ASSERT_EQ_DBL(w[0], 2.0, 4.0E-10, "dsygvd vector eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 4.0E-10, "dsygvd vector eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 4.0E-10, "dsygvd vector eigenvalue 2");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 0, "dsygvd vectors");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 1, "dsygvd vectors");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 2, "dsygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 1, "dsygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 2, "dsygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 1, 2, "dsygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 0, w[0], "dsygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 1, w[1], "dsygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 2, w[2], "dsygvd vectors");
    }
}

int main(void) {
    srand(42);
    test_dsygvd_basic();
    print_test_summary("dsygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
