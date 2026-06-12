#include "../test_common.h"

#include <stddef.h>

extern void sspgvd_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz,
                    float *work, int *lwork, int *iwork, int *liwork, int *info);

static void multiply_symmetric_vector(const float *a, int n, int lda, const float *vector, float *result) {
    int row;

    for (row = 0; row < n; row++) {
        float accum = 0.0F;
        int col;

        for (col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void assert_b_column_normalized(const float *b, int n, int ldb, const float *vectors, int ldv, int column,
                                       const char *label) {
    float b_times_v[3] = {0.0F};
    float inner = 0.0F;
    char message[128];
    int row;

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += vectors[row + (column * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s column %d B-normalized", label, column);
    ASSERT_EQ_FLT(inner, 1.0F, 4.0E-4F, message);
}

static void assert_b_columns_orthogonal(const float *b, int n, int ldb, const float *vectors, int ldv, int left_col,
                                        int right_col, const char *label) {
    float b_times_v[3] = {0.0F};
    float inner = 0.0F;
    char message[128];
    int row;

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += vectors[row + (left_col * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d B-orthogonal", label, left_col, right_col);
    ASSERT_EQ_FLT(inner, 0.0F, 4.0E-4F, message);
}

static void assert_generalized_residual(const float *a, const float *b, int n, int lda, const float *vectors, int ldv,
                                        int column, float eigenvalue, const char *label) {
    float a_times_v[3] = {0.0F};
    float b_times_v[3] = {0.0F};
    int row;

    multiply_symmetric_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    multiply_symmetric_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        char message[128];
        float residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_FLT(residual, 0.0F, 5.0E-4F, message);
    }
}

static void test_sspgvd_basic(void) {
    TEST_SUITE("sspgvd_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float ap[3] = {2.0F, 0.0F, 4.0F};
        float bp[3] = {1.0F, 0.0F, 1.0F};
        float w[2] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[8] = {0.0F};
        int lwork = 8;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        sspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "sspgvd invalid itype");
    }

    TEST_CASE("Invalid ldz returns argument error when eigenvectors requested");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float ap[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float w[3] = {0.0F};
        float z[6] = {0.0F};
        int ldz = 2;
        float work[16] = {0.0F};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        sspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -9, "sspgvd invalid ldz");
    }

    TEST_CASE("Workspace query reports the minimum sizes and exact-size execution succeeds");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float ap_query[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp_query[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work_query[1] = {0.0F};
        int lwork = -1;
        int iwork_query[1] = {0};
        int liwork = -1;
        int info = -1;
        float ap[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float work[16] = {0.0F};
        int iwork[4] = {0};

        sspgvd_(&itype, &jobz, &uplo, &n, ap_query, bp_query, w, z, &ldz, work_query, &lwork, iwork_query, &liwork,
                &info);
        ASSERT_EQ_INT(info, 0, "sspgvd workspace query info");
        ASSERT_EQ_FLT(work_query[0], 9.0F, 0.0F, "sspgvd workspace query reports minimal work");
        ASSERT_EQ_INT(iwork_query[0], 1, "sspgvd workspace query reports minimal iwork");

        lwork = (int)work_query[0];
        liwork = iwork_query[0];
        sspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sspgvd exact-work execution info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "sspgvd exact-work eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "sspgvd exact-work eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "sspgvd exact-work eigenvalue 2");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float ap[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float w[3] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[16] = {0.0F};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        sspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sspgvd eigenvalue solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "sspgvd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "sspgvd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "sspgvd eigenvalue 2");
    }

    TEST_CASE("Eigenvectors are B-orthonormal and satisfy the generalized residual");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float original_a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float original_b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float ap[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[16] = {0.0F};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        sspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sspgvd vector solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "sspgvd vector eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "sspgvd vector eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "sspgvd vector eigenvalue 2");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 0, "sspgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 1, "sspgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 2, "sspgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 1, "sspgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 2, "sspgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 1, 2, "sspgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 0, w[0], "sspgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 1, w[1], "sspgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 2, w[2], "sspgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_sspgvd_basic();
    print_test_summary("sspgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
