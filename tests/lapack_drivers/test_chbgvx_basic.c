/* Tests for chbgvx_ */
#include "../test_common.h"

#include <math.h>

extern void chbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
                    float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
                    int *iwork, int *ifail, int *info);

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

static void test_chbgvx_basic(void) {
    TEST_SUITE("chbgvx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 1;
        int kb = 0;
        float _Complex ab[4] = {0};
        int ldab = 2;
        float _Complex bb[2] = {0};
        int ldbb = 1;
        float _Complex q[4] = {0};
        int ldq = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float _Complex z[4] = {0};
        int ldz = 1;
        float _Complex work[2] = {0};
        float rwork[14] = {0.0F};
        int iwork[10] = {0};
        int ifail[2] = {0};
        int info = 0;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "chbgvx rejects invalid range");
    }

    TEST_CASE("Invalid ldq returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float _Complex q[6] = {0};
        int ldq = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[3] = {0};
        float rwork[21] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -12, "chbgvx validates ldq");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float _Complex q[9] = {0};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[6] = {0};
        int ldz = 2;
        float _Complex work[3] = {0};
        float rwork[21] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -21, "chbgvx validates ldz");
    }

    TEST_CASE("Invalid value range returns argument error");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float _Complex q[3] = {0};
        int ldq = 1;
        float vl = 4.0F;
        float vu = 3.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        float _Complex work[3] = {0};
        float rwork[21] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -14, "chbgvx validates value range");
    }

    TEST_CASE("Invalid index range returns argument errors");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {0};
        int ldbb = 1;
        float _Complex q[3] = {0};
        int ldq = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 2;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        float _Complex work[3] = {0};
        float rwork[21] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -15, "chbgvx validates il");

        il = 2;
        iu = 1;
        info = 0;
        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -16, "chbgvx validates iu");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 0;
        int ka = 1;
        int kb = 0;
        float _Complex ab[1] = {make_cf(9.0F, -2.0F)};
        int ldab = 2;
        float _Complex bb[1] = {make_cf(3.0F, 0.0F)};
        int ldbb = 1;
        float _Complex q[1] = {0};
        int ldq = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = -1;
        float w[1] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[1] = {0};
        float rwork[1] = {0.0F};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = -1;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "chbgvx n=0 info");
        ASSERT_EQ_INT(m, 0, "chbgvx n=0 m");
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
        float _Complex ab[6] = {make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, sqrt_two),
                                make_cf(4.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int ldab = 2;
        float _Complex bb[3] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldbb = 1;
        float _Complex q[3] = {0};
        int ldq = 1;
        float vl = 1.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        float _Complex work[3] = {0};
        float rwork[21] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "chbgvx range V info");
        ASSERT_EQ_INT(m, 1, "chbgvx range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "chbgvx range V eigenvalue");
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
        float _Complex q[9] = {0};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[3] = {0};
        float rwork[21] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "chbgvx range I info");
        ASSERT_EQ_INT(m, 2, "chbgvx range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "chbgvx range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 4.0E-4F, "chbgvx range I eigenvalue 1");
        ASSERT_EQ_INT(ifail[0], 0, "chbgvx range I ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "chbgvx range I ifail 1");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 0, "chbgvx vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 1, "chbgvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 1, "chbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 0, w[0], "chbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 1, w[1], "chbgvx vectors");
    }
}

int main(void) {
    srand(42);
    test_chbgvx_basic();
    print_test_summary("chbgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
