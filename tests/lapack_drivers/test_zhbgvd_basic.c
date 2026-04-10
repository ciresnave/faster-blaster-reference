/* Tests for zhbgvd_ */
#include "../test_common.h"

#include <math.h>

extern void zhbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                    double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work,
                    int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void multiply_hermitian_vector(const double _Complex *a, int n, int lda, const double _Complex *vector,
                                      double _Complex *result) {
    int row;

    for (row = 0; row < n; row++) {
        double _Complex accum = 0.0 + (0.0 * _Complex_I);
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
    double _Complex inner = 0.0 + (0.0 * _Complex_I);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, &vectors[column * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        inner += conj(vectors[row + (column * ldv)]) * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s column %d B-normalized real", label, column);
    snprintf(imag_message, sizeof(imag_message), "%s column %d B-normalized imag", label, column);
    ASSERT_EQ_DBL(__real__ inner, 1.0, 4.0E-10, real_message);
    ASSERT_EQ_DBL(__imag__ inner, 0.0, 4.0E-10, imag_message);
}

static void assert_b_columns_orthogonal(const double _Complex *b, int n, int ldb, const double _Complex *vectors,
                                        int ldv, int left_col, int right_col, const char *label) {
    double _Complex b_times_v[3] = {0};
    double _Complex inner = 0.0 + (0.0 * _Complex_I);
    char real_message[128];
    char imag_message[128];
    int row;

    multiply_hermitian_vector(b, n, ldb, &vectors[right_col * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        inner += conj(vectors[row + (left_col * ldv)]) * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s columns %d and %d B-orthogonal real", label, left_col, right_col);
    snprintf(imag_message, sizeof(imag_message), "%s columns %d and %d B-orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_DBL(__real__ inner, 0.0, 4.0E-10, real_message);
    ASSERT_EQ_DBL(__imag__ inner, 0.0, 4.0E-10, imag_message);
}

static void assert_generalized_residual(const double _Complex *a, const double _Complex *b, int n, int lda,
                                        const double _Complex *vectors, int ldv, int column, double eigenvalue,
                                        const char *label) {
    double _Complex a_times_v[3] = {0};
    double _Complex b_times_v[3] = {0};
    int row;

    multiply_hermitian_vector(a, n, lda, &vectors[column * ldv], a_times_v);
    multiply_hermitian_vector(b, n, lda, &vectors[column * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        char real_message[128];
        char imag_message[128];
        const double _Complex residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_DBL(__real__ residual, 0.0, 5.0E-10, real_message);
        ASSERT_EQ_DBL(__imag__ residual, 0.0, 5.0E-10, imag_message);
    }
}

static void test_zhbgvd_basic(void) {
    TEST_SUITE("zhbgvd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 1;
        int kb = 0;
        double _Complex ab[4] = {0};
        int ldab = 2;
        double _Complex bb[2] = {0};
        int ldbb = 1;
        double w[2] = {0.0};
        double _Complex z[4] = {0};
        int ldz = 2;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[32] = {0.0};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -1, "zhbgvd rejects invalid jobz");
    }

    TEST_CASE("Invalid ldbb returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[1] = {0};
        int ldbb = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[32] = {0.0};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -9, "zhbgvd validates ldbb");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[3] = {0};
        int lwork = 3;
        double rwork[8] = {0.0};
        int lrwork = 8;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -14, "zhbgvd validates lwork");
    }

    TEST_CASE("Insufficient lrwork returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[16] = {0.0};
        int lrwork = 16;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -16, "zhbgvd validates lrwork");
    }

    TEST_CASE("Insufficient liwork returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[64] = {0.0};
        int lrwork = 64;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -18, "zhbgvd validates liwork");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[1] = {0.0};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhbgvd workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 15.0, 1.0E-12, "zhbgvd workspace query lwork");
        ASSERT_EQ_DBL(rwork[0], 34.0, 1.0E-12, "zhbgvd workspace query lrwork");
        ASSERT_EQ_INT(iwork[0], 18, "zhbgvd workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 1;
        int kb = 0;
        double _Complex ab[1] = {make_cd(9.0, -2.0)};
        int ldab = 2;
        double _Complex bb[1] = {make_cd(3.0, 0.0)};
        int ldbb = 1;
        double w[1] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[1] = {0};
        int lwork = 1;
        double rwork[1] = {0.0};
        int lrwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhbgvd n=0 info");
    }

    TEST_CASE("Jobz N returns sorted generalized eigenvalues from upper band input");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(0.0, sqrt_two),
                                 make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        int ldab = 2;
        double _Complex bb[3] = {make_cd(1.0, 0.0), make_cd(2.0, 0.0), make_cd(1.0, 0.0)};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[64] = {0};
        int lwork = 64;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhbgvd eigenvalues info");
        ASSERT_EQ_DBL(w[0], 1.0, 4.0E-10, "zhbgvd eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 4.0E-10, "zhbgvd eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 4.0E-10, "zhbgvd eigenvalue 2");
    }

    TEST_CASE("Jobz V returns B-orthonormal generalized eigenvectors from lower band input");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        int ka = 1;
        int kb = 0;
        const double _Complex original_a[9] = {make_cd(2.0, 0.0),      make_cd(0.0, -sqrt_two), make_cd(0.0, 0.0),
                                               make_cd(0.0, sqrt_two), make_cd(4.0, 0.0),       make_cd(0.0, 0.0),
                                               make_cd(0.0, 0.0),      make_cd(0.0, 0.0),       make_cd(5.0, 0.0)};
        const double _Complex original_b[9] = {make_cd(1.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 0.0),
                                               make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(0.0, 0.0),
                                               make_cd(0.0, 0.0), make_cd(0.0, 0.0), make_cd(1.0, 0.0)};
        double _Complex ab[6] = {make_cd(2.0, 0.0), make_cd(0.0, -sqrt_two), make_cd(4.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(5.0, 0.0),       make_cd(0.0, 0.0)};
        int ldab = 2;
        double _Complex bb[3] = {make_cd(1.0, 0.0), make_cd(2.0, 0.0), make_cd(1.0, 0.0)};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[64] = {0};
        int lwork = 64;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhbgvd vectors info");
        ASSERT_EQ_DBL(w[0], 1.0, 4.0E-10, "zhbgvd vectors eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 4.0E-10, "zhbgvd vectors eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 4.0E-10, "zhbgvd vectors eigenvalue 2");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 0, "zhbgvd vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 1, "zhbgvd vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 2, "zhbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 1, "zhbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 2, "zhbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 1, 2, "zhbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 0, w[0], "zhbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 1, w[1], "zhbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 2, w[2], "zhbgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_zhbgvd_basic();
    print_test_summary("zhbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
