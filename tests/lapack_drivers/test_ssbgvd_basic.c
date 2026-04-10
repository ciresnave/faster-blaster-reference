#include "../test_common.h"

#include <stddef.h>

extern void ssbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                    float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);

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

static void test_ssbgvd_basic(void) {
    TEST_SUITE("ssbgvd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 0;
        int kb = 0;
        float ab[2] = {2.0F, 4.0F};
        int ldab = 1;
        float bb[2] = {1.0F, 1.0F};
        int ldbb = 1;
        float w[2] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[16] = {0.0F};
        int lwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "ssbgvd invalid jobz");
    }

    TEST_CASE("Invalid ldbb returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int ka = 0;
        int kb = 0;
        float ab[2] = {2.0F, 4.0F};
        int ldab = 1;
        float bb[2] = {1.0F, 1.0F};
        int ldbb = 0;
        float w[2] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[16] = {0.0F};
        int lwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -9, "ssbgvd invalid ldbb");
    }

    TEST_CASE("Insufficient workspace returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        float ab[3] = {2.0F, 6.0F, 5.0F};
        int ldab = 1;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -14, "ssbgvd insufficient work");
    }

    TEST_CASE("Insufficient integer workspace returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        float ab[3] = {2.0F, 6.0F, 5.0F};
        int ldab = 1;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[37] = {0.0F};
        int lwork = 37;
        int iwork[17] = {0};
        int liwork = 17;
        int info = 0;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -16, "ssbgvd insufficient iwork");
    }

    TEST_CASE("Workspace query reports recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        float ab[3] = {2.0F, 6.0F, 5.0F};
        int ldab = 1;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[1] = {0.0F};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssbgvd workspace query info");
        ASSERT_EQ_FLT(work[0], 37.0F, 1.0E-4F, "ssbgvd workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 18, "ssbgvd workspace query liwork");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 0;
        int kb = 0;
        float ab[1] = {0.0F};
        int ldab = 1;
        float bb[1] = {0.0F};
        int ldbb = 1;
        float w[1] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssbgvd quick return info");
    }

    TEST_CASE("Eigenvalues and eigenvectors match the diagonal generalized problem");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        float original_a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float original_b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float ab[3] = {2.0F, 6.0F, 5.0F};
        int ldab = 1;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[64] = {0.0F};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssbgvd solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "ssbgvd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "ssbgvd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "ssbgvd eigenvalue 2");
        assert_b_column_normalized(original_b, n, n, z, ldz, 0, "ssbgvd vectors");
        assert_b_column_normalized(original_b, n, n, z, ldz, 1, "ssbgvd vectors");
        assert_b_column_normalized(original_b, n, n, z, ldz, 2, "ssbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, n, z, ldz, 0, 1, "ssbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, n, z, ldz, 0, 2, "ssbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, n, z, ldz, 1, 2, "ssbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 0, w[0], "ssbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 1, w[1], "ssbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 2, w[2], "ssbgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_ssbgvd_basic();
    print_test_summary("ssbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
