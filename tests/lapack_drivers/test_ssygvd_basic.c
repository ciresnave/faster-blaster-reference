#include "../test_common.h"

#include <stddef.h>

extern void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                    float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);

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

static void test_ssygvd_basic(void) {
    TEST_SUITE("ssygvd_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float b[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 2;
        float w[2] = {0.0F};
        float work[32] = {0.0F};
        int lwork = 32;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        ssygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "ssygvd invalid itype");
    }

    TEST_CASE("Insufficient work returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float w[3] = {0.0F};
        float work[8] = {0.0F};
        int lwork = 8;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        ssygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -11, "ssygvd insufficient work");
    }

    TEST_CASE("Workspace query reports the minimum sizes and exact-size execution succeeds");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float a_query[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b_query[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float w[3] = {0.0F};
        float work_query[1] = {0.0F};
        int lwork = -1;
        int iwork_query[1] = {0};
        int liwork = -1;
        int info = -1;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float work[9] = {0.0F};
        int iwork[1] = {0};

        ssygvd_(&itype, &jobz, &uplo, &n, a_query, &lda, b_query, &ldb, w, work_query, &lwork, iwork_query, &liwork,
                &info);
        ASSERT_EQ_INT(info, 0, "ssygvd workspace query info");
        ASSERT_EQ_FLT(work_query[0], 9.0F, 0.0F, "ssygvd workspace query reports minimal work");
        ASSERT_EQ_INT(iwork_query[0], 1, "ssygvd workspace query reports minimal iwork");

        lwork = (int)work_query[0];
        liwork = iwork_query[0];
        ssygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssygvd exact-work execution info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "ssygvd exact-work eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "ssygvd exact-work eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "ssygvd exact-work eigenvalue 2");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float w[3] = {0.0F};
        float work[64] = {0.0F};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        ssygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssygvd eigenvalue solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "ssygvd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "ssygvd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "ssygvd eigenvalue 2");
    }

    TEST_CASE("Eigenvectors are B-orthonormal and satisfy the generalized residual");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        float original_a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float original_b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float w[3] = {0.0F};
        float work[64] = {0.0F};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        ssygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssygvd vector solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "ssygvd vector eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "ssygvd vector eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "ssygvd vector eigenvalue 2");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 0, "ssygvd vectors");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 1, "ssygvd vectors");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 2, "ssygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 1, "ssygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 2, "ssygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 1, 2, "ssygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 0, w[0], "ssygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 1, w[1], "ssygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 2, w[2], "ssygvd vectors");
    }
}

int main(void) {
    srand(42);
    test_ssygvd_basic();
    print_test_summary("ssygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
