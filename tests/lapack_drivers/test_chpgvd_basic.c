#include "../test_common.h"

#include <stddef.h>

extern void chpgvd_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *w,
                    float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return csetf(real_part, imag_part);
}

static void multiply_hermitian_vector(const float _Complex *a, int n, int lda, const float _Complex *vector,
                                      float _Complex *result) {
    int row;

    for (row = 0; row < n; row++) {
        float _Complex accum = csetf(0.0F, 0.0F);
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
    float _Complex inner = csetf(0.0F, 0.0F);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += conjf(vectors[row + (column * ldv)]) * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s column %d real", label, column);
    snprintf(imag_message, sizeof(imag_message), "%s column %d imag", label, column);
    ASSERT_EQ_FLT(__real__ inner, 1.0F, 4.0E-4F, real_message);
    ASSERT_EQ_FLT(__imag__ inner, 0.0F, 4.0E-4F, imag_message);
}

static void assert_b_columns_orthogonal(const float _Complex *b, int n, int ldb, const float _Complex *vectors, int ldv,
                                        int left_col, int right_col, const char *label) {
    float _Complex b_times_v[3] = {0};
    float _Complex inner = csetf(0.0F, 0.0F);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += conjf(vectors[row + (left_col * ldv)]) * b_times_v[row];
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
    int row;

    multiply_hermitian_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    multiply_hermitian_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        char real_message[128];
        char imag_message[128];
        float _Complex residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_FLT(__real__ residual, 0.0F, 5.0E-4F, real_message);
        ASSERT_EQ_FLT(__imag__ residual, 0.0F, 5.0E-4F, imag_message);
    }
}

static void test_chpgvd_basic(void) {
    TEST_SUITE("chpgvd_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F)};
        float _Complex bp[3] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float w[2] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[8] = {0.0F};
        int lrwork = 8;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        chpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "chpgvd invalid itype");
    }

    TEST_CASE("Invalid ldz returns argument error when eigenvectors requested");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex bp[6] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float w[3] = {0.0F};
        float _Complex z[6] = {0};
        int ldz = 2;
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        chpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -9, "chpgvd invalid ldz");
    }

    TEST_CASE("Workspace query reports the minimum sizes and exact-size execution succeeds");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex ap_query[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F),
                                      make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex bp_query[6] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F),
                                      make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work_query[1] = {0};
        int lwork = -1;
        float rwork_query[1] = {0.0F};
        int lrwork = -1;
        int iwork_query[1] = {0};
        int liwork = -1;
        int info = -1;
        float _Complex ap[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex bp[6] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex work[193] = {0};
        float rwork[9] = {0.0F};
        int iwork[1] = {0};

        chpgvd_(&itype, &jobz, &uplo, &n, ap_query, bp_query, w, z, &ldz, work_query, &lwork, rwork_query, &lrwork,
                iwork_query, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chpgvd workspace query info");
        ASSERT_EQ_FLT(__real__ work_query[0], 193.0F, 0.0F, "chpgvd workspace query reports minimal work");
        ASSERT_EQ_FLT(__imag__ work_query[0], 0.0F, 0.0F, "chpgvd workspace query keeps imaginary work query zero");
        ASSERT_EQ_FLT(rwork_query[0], 9.0F, 0.0F, "chpgvd workspace query reports minimal rwork");
        ASSERT_EQ_INT(iwork_query[0], 1, "chpgvd workspace query reports minimal iwork");

        lwork = (int)__real__ work_query[0];
        lrwork = (int)rwork_query[0];
        liwork = iwork_query[0];
        chpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chpgvd exact-work execution info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "chpgvd exact-work eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "chpgvd exact-work eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "chpgvd exact-work eigenvalue 2");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex bp[6] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float w[3] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[193] = {0};
        int lwork = 193;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        chpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chpgvd eigenvalue solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "chpgvd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "chpgvd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "chpgvd eigenvalue 2");
    }

    TEST_CASE("Eigenvectors are B-orthonormal and satisfy the generalized residual");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex original_a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                        make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F),
                                        make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex original_b[9] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                        make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                                        make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float _Complex ap[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(6.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex bp[6] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[193] = {0};
        int lwork = 193;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        chpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "chpgvd vector solve info");
        ASSERT_EQ_FLT(w[0], 2.0F, 4.0E-4F, "chpgvd vector eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 4.0E-4F, "chpgvd vector eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 4.0E-4F, "chpgvd vector eigenvalue 2");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 0, "chpgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 1, "chpgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 2, "chpgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 1, "chpgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 2, "chpgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 1, 2, "chpgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 0, w[0], "chpgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 1, w[1], "chpgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 2, w[2], "chpgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_chpgvd_basic();
    print_test_summary("chpgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
