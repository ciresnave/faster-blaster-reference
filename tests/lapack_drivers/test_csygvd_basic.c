#include "../test_common.h"

#include <stddef.h>

// NOLINTNEXTLINE(readability-identifier-naming)
extern void csygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);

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

static void test_csygvd_basic(void) {
    TEST_SUITE("csygvd_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F)};
        int lda = 2;
        float _Complex b[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldb = 2;
        float w[2] = {0.0F};
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        csygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "csygvd invalid itype");
    }

    TEST_CASE("Insufficient work returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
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
        float w[3] = {0.0F};
        float _Complex work[5] = {0};
        int lwork = 5;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        csygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -11, "csygvd insufficient work");
    }

    TEST_CASE("Workspace query reports minima and exact-size execution succeeds");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex a_query[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                     make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                                     make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int lda = 3;
        float _Complex b_query[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                     make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                                     make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldb = 3;
        float w[3] = {0.0F};
        float _Complex work_query[1] = {0};
        int lwork = -1;
        float rwork_query[1] = {0.0F};
        int lrwork = -1;
        int iwork_query[1] = {0};
        int liwork = -1;
        int info = -1;
        float _Complex a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex work[15] = {0};
        float rwork[6] = {0.0F};
        int iwork[3] = {0};

        csygvd_(&itype, &jobz, &uplo, &n, a_query, &lda, b_query, &ldb, w, work_query, &lwork, rwork_query, &lrwork,
                iwork_query, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "csygvd workspace query info");
        ASSERT_EQ_FLT(__real__ work_query[0], 15.0F, 0.0F, "csygvd workspace query work");
        ASSERT_EQ_FLT(__imag__ work_query[0], 0.0F, 0.0F, "csygvd workspace query imag");
        ASSERT_EQ_FLT(rwork_query[0], 6.0F, 0.0F, "csygvd workspace query rwork");
        ASSERT_EQ_INT(iwork_query[0], 3, "csygvd workspace query iwork");

        lwork = (int)__real__ work_query[0];
        lrwork = (int)rwork_query[0];
        liwork = iwork_query[0];
        csygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "csygvd exact-work info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "csygvd exact-work eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "csygvd exact-work eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "csygvd exact-work eigenvalue 2");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        int itype = 1;
        char jobz = 'N';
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
        float w[3] = {0.0F};
        float _Complex work[15] = {0};
        int lwork = 15;
        float rwork[6] = {0.0F};
        int lrwork = 6;
        int iwork[3] = {0};
        int liwork = 3;
        int info = 0;

        csygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "csygvd eigenvalue solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "csygvd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "csygvd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "csygvd eigenvalue 2");
    }

    TEST_CASE("Eigenvectors are B-orthonormal and satisfy the generalized residual");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        float _Complex original_a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                        make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                                        make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex original_b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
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
        float w[3] = {0.0F};
        float _Complex work[15] = {0};
        int lwork = 15;
        float rwork[6] = {0.0F};
        int lrwork = 6;
        int iwork[3] = {0};
        int liwork = 3;
        int info = 0;

        csygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "csygvd vector solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "csygvd vector eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "csygvd vector eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "csygvd vector eigenvalue 2");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 0, "csygvd vectors");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 1, "csygvd vectors");
        assert_b_column_normalized(original_b, n, ldb, a, lda, 2, "csygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 1, "csygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 2, "csygvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 1, 2, "csygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 0, w[0], "csygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 1, w[1], "csygvd vectors");
        assert_generalized_residual(original_a, original_b, n, lda, a, lda, 2, w[2], "csygvd vectors");
    }
}

int main(void) {
    srand(42);
    test_csygvd_basic();
    print_test_summary("csygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
