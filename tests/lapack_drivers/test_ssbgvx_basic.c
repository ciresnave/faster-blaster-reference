#include "../test_common.h"

#include <math.h>
#include <stddef.h>

extern void ssbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb,
                    int *ldbb, float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
                    float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);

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

    multiply_symmetric_vector(b, n, ldb, &vectors[(ptrdiff_t)column * ldv], b_times_v);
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

    multiply_symmetric_vector(b, n, ldb, &vectors[(ptrdiff_t)right_col * ldv], b_times_v);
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

    multiply_symmetric_vector(a, n, lda, &vectors[(ptrdiff_t)column * ldv], a_times_v);
    multiply_symmetric_vector(b, n, lda, &vectors[(ptrdiff_t)column * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        char message[128];
        const float residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_FLT(residual, 0.0F, 5.0E-4F, message);
    }
}

static void test_ssbgvx_basic(void) {
    TEST_SUITE("ssbgvx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 1;
        int kb = 0;
        float ab[4] = {0.0F};
        int ldab = 2;
        float bb[2] = {0.0F};
        int ldbb = 1;
        float q[4] = {0.0F};
        int ldq = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float z[4] = {0.0F};
        int ldz = 1;
        float work[6] = {0.0F};
        int iwork[10] = {0};
        int ifail[2] = {0};
        int info = 0;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "ssbgvx rejects invalid range");
    }

    TEST_CASE("Invalid ldq returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F};
        int ldab = 2;
        float bb[3] = {0.0F};
        int ldbb = 1;
        float q[6] = {0.0F};
        int ldq = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[9] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -12, "ssbgvx validates ldq");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F};
        int ldab = 2;
        float bb[3] = {0.0F};
        int ldbb = 1;
        float q[9] = {0.0F};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[6] = {0.0F};
        int ldz = 2;
        float work[9] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -21, "ssbgvx validates ldz");
    }

    TEST_CASE("Invalid value range returns argument error");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F};
        int ldab = 2;
        float bb[3] = {0.0F};
        int ldbb = 1;
        float q[3] = {0.0F};
        int ldq = 1;
        float vl = 4.0F;
        float vu = 3.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[3] = {0.0F};
        int ldz = 1;
        float work[9] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -14, "ssbgvx validates value range");
    }

    TEST_CASE("Invalid index range returns argument errors");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F};
        int ldab = 2;
        float bb[3] = {0.0F};
        int ldbb = 1;
        float q[3] = {0.0F};
        int ldq = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 2;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[3] = {0.0F};
        int ldz = 1;
        float work[9] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -15, "ssbgvx validates il");

        il = 2;
        iu = 1;
        info = 0;
        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -16, "ssbgvx validates iu");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 0;
        int ka = 1;
        int kb = 0;
        float ab[1] = {9.0F};
        int ldab = 2;
        float bb[1] = {3.0F};
        int ldbb = 1;
        float q[1] = {0.0F};
        int ldq = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = -1;
        float w[1] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = -1;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssbgvx n=0 info");
        ASSERT_EQ_INT(m, 0, "ssbgvx n=0 m");
    }

    TEST_CASE("Range V returns eigenvalues inside the interval");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, sqrt_two, 4.0F, 0.0F, 5.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float q[3] = {0.0F};
        int ldq = 1;
        float vl = 1.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[3] = {0.0F};
        int ldz = 1;
        float work[9] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssbgvx range V info");
        ASSERT_EQ_INT(m, 1, "ssbgvx range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "ssbgvx range V eigenvalue");
    }

    TEST_CASE("Range I returns selected B-orthonormal generalized eigenvectors");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'V';
        char range = 'I';
        char uplo = 'L';
        int n = 3;
        int ka = 1;
        int kb = 0;
        const float original_a[9] = {2.0F, sqrt_two, 0.0F, sqrt_two, 4.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        const float original_b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float ab[6] = {2.0F, sqrt_two, 4.0F, 0.0F, 5.0F, 0.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float q[9] = {0.0F};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[9] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssbgvx range I info");
        ASSERT_EQ_INT(m, 2, "ssbgvx range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "ssbgvx range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 4.0E-4F, "ssbgvx range I eigenvalue 1");
        ASSERT_EQ_INT(ifail[0], 0, "ssbgvx range I ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "ssbgvx range I ifail 1");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 0, "ssbgvx vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 1, "ssbgvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 1, "ssbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 0, w[0], "ssbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 1, w[1], "ssbgvx vectors");
    }
}

int main(void) {
    srand(42);
    test_ssbgvx_basic();
    print_test_summary("ssbgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
