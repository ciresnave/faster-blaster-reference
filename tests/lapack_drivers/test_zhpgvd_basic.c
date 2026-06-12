#include "../test_common.h"

#include <stddef.h>

extern void zhpgvd_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp, double *w,
                    double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return cset(real_part, imag_part);
}

static void multiply_hermitian_vector(const double _Complex *a, int n, int lda, const double _Complex *vector,
                                      double _Complex *result) {
    int row;

    for (row = 0; row < n; row++) {
        double _Complex accum = cset(0.0, 0.0);
        int col;

        for (col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void assert_b_column_normalized(const double _Complex *b, int n, int ldb, const double _Complex *vectors,
                                       int ldv, int column, const char *label) {
    double _Complex b_times_v[3] = {0};
    double _Complex inner = cset(0.0, 0.0);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += conj(vectors[row + (column * ldv)]) * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s column %d real", label, column);
    snprintf(imag_message, sizeof(imag_message), "%s column %d imag", label, column);
    ASSERT_EQ_DBL(__real__ inner, 1.0, 1.0E-12, real_message);
    ASSERT_EQ_DBL(__imag__ inner, 0.0, 1.0E-12, imag_message);
}

static void assert_b_columns_orthogonal(const double _Complex *b, int n, int ldb, const double _Complex *vectors,
                                        int ldv, int left_col, int right_col, const char *label) {
    double _Complex b_times_v[3] = {0};
    double _Complex inner = cset(0.0, 0.0);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += conj(vectors[row + (left_col * ldv)]) * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s columns %d and %d real", label, left_col, right_col);
    snprintf(imag_message, sizeof(imag_message), "%s columns %d and %d imag", label, left_col, right_col);
    ASSERT_EQ_DBL(__real__ inner, 0.0, 1.0E-12, real_message);
    ASSERT_EQ_DBL(__imag__ inner, 0.0, 1.0E-12, imag_message);
}

static void assert_generalized_residual(const double _Complex *a, const double _Complex *b, int n, int lda,
                                        const double _Complex *vectors, int ldv, int column, double eigenvalue,
                                        const char *label) {
    double _Complex a_times_v[3] = {0};
    double _Complex b_times_v[3] = {0};
    int row;

    multiply_hermitian_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    multiply_hermitian_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        char real_message[128];
        char imag_message[128];
        double _Complex residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_DBL(__real__ residual, 0.0, 5.0E-12, real_message);
        ASSERT_EQ_DBL(__imag__ residual, 0.0, 5.0E-12, imag_message);
    }
}

static void test_zhpgvd_basic(void) {
    TEST_SUITE("zhpgvd_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(4.0, 0.0)};
        double _Complex bp[3] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double w[2] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int lrwork = 8;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        zhpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "zhpgvd invalid itype");
    }

    TEST_CASE("Invalid ldz returns argument error when eigenvectors requested");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(6.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double _Complex bp[6] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double w[3] = {0.0};
        double _Complex z[6] = {0};
        int ldz = 2;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[16] = {0.0};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        zhpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -9, "zhpgvd invalid ldz");
    }

    TEST_CASE("Workspace query reports the minimum sizes and exact-size execution succeeds");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex ap_query[6] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(6.0, 0.0),
                                       make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double _Complex bp_query[6] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0),
                                       make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work_query[1] = {0};
        int lwork = -1;
        double rwork_query[1] = {0.0};
        int lrwork = -1;
        int iwork_query[1] = {0};
        int liwork = -1;
        int info = -1;
        double _Complex ap[6] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(6.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double _Complex bp[6] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double _Complex work[193] = {0};
        double rwork[9] = {0.0};
        int iwork[1] = {0};

        zhpgvd_(&itype, &jobz, &uplo, &n, ap_query, bp_query, w, z, &ldz, work_query, &lwork, rwork_query, &lrwork,
                iwork_query, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhpgvd workspace query info");
        ASSERT_EQ_DBL(__real__ work_query[0], 193.0, 0.0, "zhpgvd workspace query reports minimal work");
        ASSERT_EQ_DBL(__imag__ work_query[0], 0.0, 0.0, "zhpgvd workspace query keeps imaginary work query zero");
        ASSERT_EQ_DBL(rwork_query[0], 9.0, 0.0, "zhpgvd workspace query reports minimal rwork");
        ASSERT_EQ_INT(iwork_query[0], 1, "zhpgvd workspace query reports minimal iwork");

        lwork = (int)__real__ work_query[0];
        lrwork = (int)rwork_query[0];
        liwork = iwork_query[0];
        zhpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhpgvd exact-work execution info");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "zhpgvd exact-work eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "zhpgvd exact-work eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "zhpgvd exact-work eigenvalue 2");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(6.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double _Complex bp[6] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double w[3] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[193] = {0};
        int lwork = 193;
        double rwork[16] = {0.0};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        zhpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhpgvd eigenvalue solve info");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "zhpgvd eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "zhpgvd eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "zhpgvd eigenvalue 2");
    }

    TEST_CASE("Eigenvectors are B-orthonormal and satisfy the generalized residual");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex original_a[9] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0),
                                         make_cd(0.0, 0.0), make_cd(6.0, 0.0), make_cd(0.0, 0.0),
                                         make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double _Complex original_b[9] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0),
                                         make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(0.0, 0.0),
                                         make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double _Complex ap[6] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(6.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double _Complex bp[6] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[193] = {0};
        int lwork = 193;
        double rwork[16] = {0.0};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        zhpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhpgvd vector solve info");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "zhpgvd vector eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "zhpgvd vector eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "zhpgvd vector eigenvalue 2");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 0, "zhpgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 1, "zhpgvd vectors");
        assert_b_column_normalized(original_b, n, 3, z, ldz, 2, "zhpgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 1, "zhpgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 0, 2, "zhpgvd vectors");
        assert_b_columns_orthogonal(original_b, n, 3, z, ldz, 1, 2, "zhpgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 0, w[0], "zhpgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 1, w[1], "zhpgvd vectors");
        assert_generalized_residual(original_a, original_b, n, 3, z, ldz, 2, w[2], "zhpgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_zhpgvd_basic();
    print_test_summary("zhpgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
