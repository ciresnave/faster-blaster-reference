#include "../test_common.h"

#include <math.h>
#include <stddef.h>

extern void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda,
                    float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork, int *iwork, int *ifail, int *info);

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
        const float residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_FLT(residual, 0.0F, 5.0E-4F, message);
    }
}

static void test_ssygvx_basic(void) {
    TEST_SUITE("ssygvx_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float b[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[32] = {0.0F};
        int lwork = 32;
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        ssygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "ssygvx invalid itype");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float b[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[32] = {0.0F};
        int lwork = 32;
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        ssygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "ssygvx invalid range");
    }

    TEST_CASE("Insufficient work returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[7] = {0.0F};
        int lwork = 7;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "ssygvx insufficient work");
    }

    TEST_CASE("Range V returns eigenvalues inside the interval");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float vl = 2.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[64] = {0.0F};
        int lwork = 64;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssygvx range V info");
        ASSERT_EQ_INT(m, 1, "ssygvx range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "ssygvx range V eigenvalue");
    }

    TEST_CASE("Range I returns selected B-orthonormal eigenvectors");
    {
        int itype = 1;
        char jobz = 'V';
        char range = 'I';
        char uplo = 'L';
        int n = 3;
        const float original_a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        const float original_b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[64] = {0.0F};
        int lwork = 64;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssygvx range I info");
        ASSERT_EQ_INT(m, 2, "ssygvx range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "ssygvx range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 4.0E-4F, "ssygvx range I eigenvalue 1");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 0, "ssygvx vectors");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 1, "ssygvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, z, ldz, 0, 1, "ssygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 0, w[0], "ssygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 1, w[1], "ssygvx vectors");
    }
}

int main(void) {
    srand(42);
    test_ssygvx_basic();
    print_test_summary("ssygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}