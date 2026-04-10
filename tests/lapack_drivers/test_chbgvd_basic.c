/* Tests for chbgvd_ */
#include "../test_common.h"

#include <math.h>

extern void chbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
                    int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void multiply_hermitian_vector(const float _Complex *a, int n, int lda, const float _Complex *vector,
                                      float _Complex *result) {
    int row;

    for (row = 0; row < n; row++) {
        float _Complex accum = 0.0F + (0.0F * _Complex_I);
        int col;

        for (col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void assert_b_column_normalized(const float _Complex *b, int n, int ldb, const float _Complex *vectors, int ldv,
                                       int column, const char *label) {
    float _Complex b_times_v[3] = {0};
    float _Complex inner = 0.0F + (0.0F * _Complex_I);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, &vectors[column * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        inner += conjf(vectors[row + (column * ldv)]) * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s column %d B-normalized real", label, column);
    snprintf(imag_message, sizeof(imag_message), "%s column %d B-normalized imag", label, column);
    ASSERT_EQ_FLT(__real__ inner, 1.0F, 4.0E-4F, real_message);
    ASSERT_EQ_FLT(__imag__ inner, 0.0F, 4.0E-4F, imag_message);
}

static void assert_b_columns_orthogonal(const float _Complex *b, int n, int ldb, const float _Complex *vectors, int ldv,
                                        int left_col, int right_col, const char *label) {
    float _Complex b_times_v[3] = {0};
    float _Complex inner = 0.0F + (0.0F * _Complex_I);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, &vectors[right_col * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        inner += conjf(vectors[row + (left_col * ldv)]) * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s columns %d and %d B-orthogonal real", label, left_col, right_col);
    snprintf(imag_message, sizeof(imag_message), "%s columns %d and %d B-orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_FLT(__real__ inner, 0.0F, 4.0E-4F, real_message);
    ASSERT_EQ_FLT(__imag__ inner, 0.0F, 4.0E-4F, imag_message);
}

static void assert_generalized_residual(const float _Complex *a, const float _Complex *b, int n, int lda,
                                        const float _Complex *vectors, int ldv, int column, float eigenvalue,
                                        const char *label) {
    float _Complex a_times_v[3] = {0};
    float _Complex b_times_v[3] = {0};
    int row;

    multiply_hermitian_vector(a, n, lda, &vectors[column * ldv], a_times_v);
    multiply_hermitian_vector(b, n, lda, &vectors[column * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        char real_message[128];
        char imag_message[128];
        const float _Complex residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_FLT(__real__ residual, 0.0F, 5.0E-4F, real_message);
        ASSERT_EQ_FLT(__imag__ residual, 0.0F, 5.0E-4F, imag_message);
    }
}

static void test_chbgvd_basic(void) {
    TEST_SUITE("chbgvd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 1;
        int kb = 0;
        float _Complex ab[4] = {0};
        int ldab = 2;
        float _Complex bb[2] = {0};
        int ldbb = 1;
        float w[2] = {0.0F};
        float _Complex z[4] = {0};
        int ldz = 2;
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[32] = {0.0F};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -1, "chbgvd rejects invalid jobz");
    }

    TEST_CASE("Invalid ldbb returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[1] = {0};
        int ldbb = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[32] = {0.0F};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -9, "chbgvd validates ldbb");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[3] = {0};
        int lwork = 3;
        float rwork[8] = {0.0F};
        int lrwork = 8;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -14, "chbgvd validates lwork");
    }

    TEST_CASE("Insufficient lrwork returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -16, "chbgvd validates lrwork");
    }

    TEST_CASE("Insufficient liwork returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[64] = {0.0F};
        int lrwork = 64;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -18, "chbgvd validates liwork");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[1] = {0};
        int lwork = -1;
        float rwork[1] = {0.0F};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chbgvd workspace query info");
        ASSERT_EQ_FLT(__real__ work[0], 15.0F, 1.0E-5F, "chbgvd workspace query lwork");
        ASSERT_EQ_FLT(rwork[0], 34.0F, 1.0E-5F, "chbgvd workspace query lrwork");
        ASSERT_EQ_INT(iwork[0], 18, "chbgvd workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 1;
        int kb = 0;
        float _Complex ab[1] = {make_cf(9.0F, -2.0F)};
        int ldab = 2;
        float _Complex bb[1] = {make_cf(3.0F, 0.0F)};
        int ldbb = 1;
        float w[1] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[1] = {0};
        int lwork = 1;
        float rwork[1] = {0.0F};
        int lrwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chbgvd n=0 info");
    }

    TEST_CASE("Jobz N returns sorted generalized eigenvalues from upper band input");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, sqrt_two),
                                make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int ldab = 2;
        float _Complex bb[3] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chbgvd eigenvalues info");
        ASSERT_EQ_FLT(w[0], 1.0F, 4.0E-4F, "chbgvd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "chbgvd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "chbgvd eigenvalue 2");
    }

    TEST_CASE("Jobz V returns B-orthonormal generalized eigenvectors from lower band input");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        int ka = 1;
        int kb = 0;
        const float _Complex original_a[9] = {make_cf(2.0F, 0.0F),     make_cf(0.0F, -sqrt_two), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, sqrt_two), make_cf(4.0F, 0.0F),      make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F),     make_cf(0.0F, 0.0F),      make_cf(5.0F, 0.0F)};
        const float _Complex original_b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex ab[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -sqrt_two), make_cf(4.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F),      make_cf(0.0F, 0.0F)};
        int ldab = 2;
        float _Complex bb[3] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chbgvd vectors info");
        ASSERT_EQ_FLT(w[0], 1.0F, 4.0E-4F, "chbgvd vectors eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "chbgvd vectors eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "chbgvd vectors eigenvalue 2");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 0, "chbgvd vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 1, "chbgvd vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 2, "chbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 1, "chbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 2, "chbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 1, 2, "chbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 0, w[0], "chbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 1, w[1], "chbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 2, w[2], "chbgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_chbgvd_basic();
    print_test_summary("chbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
