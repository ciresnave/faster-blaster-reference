#include "../test_common.h"

#include <math.h>
#include <stddef.h>

extern void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                   float *w, float *z, int *ldz, float *work, int *info);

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

static void test_ssbgv_basic(void) {
    TEST_SUITE("ssbgv_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 1;
        int kb = 0;
        float ab[4] = {0.0F};
        int ldab = 2;
        float bb[2] = {0.0F};
        int ldbb = 1;
        float w[2] = {0.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[6] = {0.0F};
        int info = 0;

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -1, "ssbgv rejects invalid jobz");
    }

    TEST_CASE("Invalid ldbb returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F};
        int ldab = 2;
        float bb[1] = {0.0F};
        int ldbb = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[9] = {0.0F};
        int info = 0;

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -9, "ssbgv validates ldbb");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F};
        int ldab = 2;
        float bb[3] = {0.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[6] = {0.0F};
        int ldz = 2;
        float work[9] = {0.0F};
        int info = 0;

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -12, "ssbgv validates ldz");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 1;
        int kb = 0;
        float ab[1] = {9.0F};
        int ldab = 2;
        float bb[1] = {3.0F};
        int ldbb = 1;
        float w[1] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int info = -1;

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "ssbgv n=0 info");
    }

    TEST_CASE("Jobz N returns sorted generalized eigenvalues from upper band input");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, sqrt_two, 4.0F, 0.0F, 5.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[9] = {0.0F};
        int info = 0;

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "ssbgv eigenvalues info");
        ASSERT_EQ_FLT(w[0], 1.0F, 4.0E-4F, "ssbgv eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "ssbgv eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "ssbgv eigenvalue 2");
    }

    TEST_CASE("Jobz V returns B-orthonormal generalized eigenvectors from lower band input");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'V';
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
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[9] = {0.0F};
        int info = 0;

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "ssbgv vectors info");
        ASSERT_EQ_FLT(w[0], 1.0F, 4.0E-4F, "ssbgv vectors eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "ssbgv vectors eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "ssbgv vectors eigenvalue 2");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 0, "ssbgv vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 1, "ssbgv vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 2, "ssbgv vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 1, "ssbgv vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 2, "ssbgv vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 1, 2, "ssbgv vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 0, w[0], "ssbgv vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 1, w[1], "ssbgv vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 2, w[2], "ssbgv vectors");
    }
}

int main(void) {
    srand(42);
    test_ssbgv_basic();
    print_test_summary("ssbgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
