#include "../test_common.h"

#include <stddef.h>

extern void dspgvd_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz,
                    double *work, int *lwork, int *iwork, int *liwork, int *info);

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
    ASSERT_EQ_DBL(inner, 1.0, 1.0E-12, message);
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
    ASSERT_EQ_DBL(inner, 0.0, 1.0E-12, message);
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
        ASSERT_EQ_DBL(residual, 0.0, 5.0E-12, message);
    }
}

static void test_dspgvd_basic(void) {
    TEST_SUITE("dspgvd_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double ap[3] = {2.0, 0.0, 4.0};
        double bp[3] = {1.0, 0.0, 1.0};
        double w[2] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[8] = {0.0};
        int lwork = 8;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        dspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dspgvd invalid itype");
    }

    TEST_CASE("Invalid ldz returns argument error when eigenvectors requested");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double w[3] = {0.0};
        double z[6] = {0.0};
        int ldz = 2;
        double work[16] = {0.0};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        dspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -9, "dspgvd invalid ldz");
    }

    TEST_CASE("Workspace query reports the minimum sizes and exact-size execution succeeds");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double ap_query[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp_query[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work_query[1] = {0.0};
        int lwork = -1;
        int iwork_query[1] = {0};
        int liwork = -1;
        int info = -1;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double work[16] = {0.0};
        int iwork[4] = {0};

        dspgvd_(&itype, &jobz, &uplo, &n, ap_query, bp_query, w, z, &ldz, work_query, &lwork, iwork_query, &liwork,
                &info);
        ASSERT_EQ_INT(info, 0, "dspgvd workspace query info");
        ASSERT_EQ_DBL(work_query[0], 9.0, 0.0, "dspgvd workspace query reports minimal work");
        ASSERT_EQ_INT(iwork_query[0], 1, "dspgvd workspace query reports minimal iwork");

        lwork = (int)work_query[0];
        liwork = iwork_query[0];
        dspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dspgvd exact-work execution info");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "dspgvd exact-work eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dspgvd exact-work eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dspgvd exact-work eigenvalue 2");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double w[3] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[16] = {0.0};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        dspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dspgvd eigenvalue solve info");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "dspgvd eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dspgvd eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dspgvd eigenvalue 2");
    }

    TEST_CASE("Eigenvectors are B-orthonormal and satisfy the generalized residual");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double original_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        double original_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[16] = {0.0};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        dspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dspgvd vector solve info");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "dspgvd vector eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dspgvd vector eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dspgvd vector eigenvalue 2");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 0, "dspgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 1, "dspgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 2, "dspgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 1, "dspgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 2, "dspgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 1, 2, "dspgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 0, w[0], "dspgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 1, w[1], "dspgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 2, w[2], "dspgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_dspgvd_basic();
    print_test_summary("dspgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
