/* Tests for zhbgvx_ */
#include "../test_common.h"

#include <math.h>

extern void zhbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                    double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il,
                    int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                    double *rwork, int *iwork, int *ifail, int *info);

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

static void test_zhbgvx_basic(void) {
    TEST_SUITE("zhbgvx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 1;
        int kb = 0;
        double _Complex ab[4] = {0};
        int ldab = 2;
        double _Complex bb[2] = {0};
        int ldbb = 1;
        double _Complex q[4] = {0};
        int ldq = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double _Complex z[4] = {0};
        int ldz = 1;
        double _Complex work[2] = {0};
        double rwork[14] = {0.0};
        int iwork[10] = {0};
        int ifail[2] = {0};
        int info = 0;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "zhbgvx rejects invalid range");
    }

    TEST_CASE("Invalid ldq returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double _Complex q[6] = {0};
        int ldq = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[3] = {0};
        double rwork[21] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -12, "zhbgvx validates ldq");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double _Complex q[9] = {0};
        int ldq = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[6] = {0};
        int ldz = 2;
        double _Complex work[3] = {0};
        double rwork[21] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -21, "zhbgvx validates ldz");
    }

    TEST_CASE("Invalid value range returns argument error");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double _Complex q[3] = {0};
        int ldq = 1;
        double vl = 4.0;
        double vu = 3.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[3] = {0};
        int ldz = 1;
        double _Complex work[3] = {0};
        double rwork[21] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -14, "zhbgvx validates value range");
    }

    TEST_CASE("Invalid index range returns argument errors");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {0};
        int ldbb = 1;
        double _Complex q[3] = {0};
        int ldq = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 2;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[3] = {0};
        int ldz = 1;
        double _Complex work[3] = {0};
        double rwork[21] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -15, "zhbgvx validates il");

        il = 2;
        iu = 1;
        info = 0;
        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -16, "zhbgvx validates iu");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 0;
        int ka = 1;
        int kb = 0;
        double _Complex ab[1] = {make_cd(9.0, -2.0)};
        int ldab = 2;
        double _Complex bb[1] = {make_cd(3.0, 0.0)};
        int ldbb = 1;
        double _Complex q[1] = {0};
        int ldq = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = -1;
        double w[1] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[1] = {0};
        double rwork[1] = {0.0};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = -1;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zhbgvx n=0 info");
        ASSERT_EQ_INT(m, 0, "zhbgvx n=0 m");
    }

    TEST_CASE("Range V returns eigenvalues inside the interval");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {make_cd(0.0, 0.0), make_cd(2.0, 0.0), make_cd(0.0, sqrt_two),
                                 make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        int ldab = 2;
        double _Complex bb[3] = {make_cd(1.0, 0.0), make_cd(2.0, 0.0), make_cd(1.0, 0.0)};
        int ldbb = 1;
        double _Complex q[3] = {0};
        int ldq = 1;
        double vl = 1.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[3] = {0};
        int ldz = 1;
        double _Complex work[3] = {0};
        double rwork[21] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zhbgvx range V info");
        ASSERT_EQ_INT(m, 1, "zhbgvx range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "zhbgvx range V eigenvalue");
    }

    TEST_CASE("Range I returns selected B-orthonormal generalized eigenvectors");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'V';
        char range = 'I';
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
        double _Complex q[9] = {0};
        int ldq = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[3] = {0};
        double rwork[21] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zhbgvx range I info");
        ASSERT_EQ_INT(m, 2, "zhbgvx range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "zhbgvx range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 4.0E-10, "zhbgvx range I eigenvalue 1");
        ASSERT_EQ_INT(ifail[0], 0, "zhbgvx range I ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "zhbgvx range I ifail 1");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 0, "zhbgvx vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 1, "zhbgvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 1, "zhbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 0, w[0], "zhbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 1, w[1], "zhbgvx vectors");
    }
}

int main(void) {
    srand(42);
    test_zhbgvx_basic();
    print_test_summary("zhbgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
