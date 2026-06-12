#include "../test_common.h"

#include <stddef.h>

// NOLINTNEXTLINE(readability-identifier-naming)
extern void csygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                    int *lda, float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                    int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                    int *iwork, int *ifail, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void multiply_symmetric_vector(const float _Complex *a, int n, int lda, const float _Complex *vector,
                                      float _Complex *result) {
    for (int row = 0; row < n; ++row) {
        float _Complex accum = make_cf(0.0F, 0.0F);

        for (int col = 0; col < n; ++col) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void assert_b_column_normalized(const float _Complex *b, int n, int ldb, const float _Complex *vectors, int ldv,
                                       int column, const char *label) {
    float _Complex b_times_v[3] = {0};
    float _Complex inner = make_cf(0.0F, 0.0F);
    char real_message[128];
    char imag_message[128];

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        inner += vectors[row + (column * ldv)] * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s column %d real", label, column);
    snprintf(imag_message, sizeof(imag_message), "%s column %d imag", label, column);
    ASSERT_EQ_FLT(__real__ inner, 1.0F, 4.0E-4F, real_message);
    ASSERT_EQ_FLT(__imag__ inner, 0.0F, 4.0E-4F, imag_message);
}

static void assert_b_columns_orthogonal(const float _Complex *b, int n, int ldb, const float _Complex *vectors, int ldv,
                                        int left_col, int right_col, const char *label) {
    float _Complex b_times_v[3] = {0};
    float _Complex inner = make_cf(0.0F, 0.0F);
    char real_message[128];
    char imag_message[128];

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        inner += vectors[row + (left_col * ldv)] * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s columns %d and %d real", label, left_col, right_col);
    snprintf(imag_message, sizeof(imag_message), "%s columns %d and %d imag", label, left_col, right_col);
    ASSERT_EQ_FLT(__real__ inner, 0.0F, 4.0E-4F, real_message);
    ASSERT_EQ_FLT(__imag__ inner, 0.0F, 4.0E-4F, imag_message);
}

static void assert_generalized_residual(const float _Complex *a, const float _Complex *b, int n, int lda,
                                        const float _Complex *vectors, int ldv, int column, float eigenvalue,
                                        const char *label) {
    float _Complex a_times_v[3] = {0};
    float _Complex b_times_v[3] = {0};

    multiply_symmetric_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    multiply_symmetric_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        char real_message[128];
        char imag_message[128];
        const float _Complex residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_FLT(__real__ residual, 0.0F, 5.0E-4F, real_message);
        ASSERT_EQ_FLT(__imag__ residual, 0.0F, 5.0E-4F, imag_message);
    }
}

static void test_csygvx_basic(void) {
    TEST_SUITE("csygvx_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F)};
        int lda = 2;
        float _Complex b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldb = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float _Complex z[4] = {0};
        int ldz = 2;
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[32] = {0.0F};
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "csygvx invalid itype");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F)};
        int lda = 2;
        float _Complex b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldb = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float _Complex z[4] = {0};
        int ldz = 2;
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[32] = {0.0F};
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -3, "csygvx invalid range");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float _Complex b[9] = {0};
        int ldb = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[1] = {0};
        int lwork = -1;
        float rwork[8] = {0.0F};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "csygvx workspace query info");
        ASSERT_EQ_FLT(__real__ work[0], 24.0F, 0.0F, "csygvx workspace query work");
        ASSERT_EQ_FLT(__imag__ work[0], 0.0F, 0.0F, "csygvx workspace query imag");
        ASSERT_EQ_FLT(rwork[0], 6.0F, 0.0F, "csygvx workspace query rwork");
    }

    TEST_CASE("Insufficient work returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldb = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[7] = {0};
        int lwork = 7;
        float rwork[8] = {0.0F};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -20, "csygvx insufficient work");
    }

    TEST_CASE("Range V returns eigenvalues inside the interval");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldb = 3;
        float vl = 2.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[24] = {0};
        int lwork = 24;
        float rwork[8] = {0.0F};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "csygvx range V info");
        ASSERT_EQ_INT(m, 1, "csygvx range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "csygvx range V eigenvalue");
    }

    TEST_CASE("Range I returns selected B-orthonormal eigenvectors");
    {
        int itype = 1;
        char jobz = 'V';
        char range = 'I';
        char uplo = 'L';
        int n = 3;
        const float _Complex original_a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        const float _Complex original_b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int lda = 3;
        float _Complex b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldb = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[24] = {0};
        int lwork = 24;
        float rwork[8] = {0.0F};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "csygvx range I info");
        ASSERT_EQ_INT(m, 2, "csygvx range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 4.0E-4F, "csygvx range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 4.0E-4F, "csygvx range I eigenvalue 1");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 0, "csygvx vectors");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 1, "csygvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, z, ldz, 0, 1, "csygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 0, w[0], "csygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 1, w[1], "csygvx vectors");
    }
}

int main(void) {
    srand(42);
    test_csygvx_basic();
    print_test_summary("csygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
