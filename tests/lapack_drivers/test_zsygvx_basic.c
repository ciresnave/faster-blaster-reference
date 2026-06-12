#include "../test_common.h"

#include <stddef.h>

// NOLINTNEXTLINE(readability-identifier-naming)
extern void zsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol,
                    int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
                    int *iwork, int *ifail, int *info);

static double _Complex make_zf(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void multiply_symmetric_vector(const double _Complex *a, int n, int lda, const double _Complex *vector,
                                      double _Complex *result) {
    for (int row = 0; row < n; ++row) {
        double _Complex accum = make_zf(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void assert_b_column_normalized(const double _Complex *b, int n, int ldb, const double _Complex *vectors,
                                       int ldv, int column, const char *label) {
    double _Complex b_times_v[3] = {0};
    double _Complex inner = make_zf(0.0, 0.0);
    char real_message[128];
    char imag_message[128];

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        inner += vectors[row + (column * ldv)] * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s column %d real", label, column);
    snprintf(imag_message, sizeof(imag_message), "%s column %d imag", label, column);
    ASSERT_EQ_DBL(__real__ inner, 1.0, 4.0E-10, real_message);
    ASSERT_EQ_DBL(__imag__ inner, 0.0, 4.0E-10, imag_message);
}

static void assert_b_columns_orthogonal(const double _Complex *b, int n, int ldb, const double _Complex *vectors,
                                        int ldv, int left_col, int right_col, const char *label) {
    double _Complex b_times_v[3] = {0};
    double _Complex inner = make_zf(0.0, 0.0);
    char real_message[128];
    char imag_message[128];

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        inner += vectors[row + (left_col * ldv)] * b_times_v[row];
    }

    snprintf(real_message, sizeof(real_message), "%s columns %d and %d real", label, left_col, right_col);
    snprintf(imag_message, sizeof(imag_message), "%s columns %d and %d imag", label, left_col, right_col);
    ASSERT_EQ_DBL(__real__ inner, 0.0, 4.0E-10, real_message);
    ASSERT_EQ_DBL(__imag__ inner, 0.0, 4.0E-10, imag_message);
}

static void assert_generalized_residual(const double _Complex *a, const double _Complex *b, int n, int lda,
                                        const double _Complex *vectors, int ldv, int column, double eigenvalue,
                                        const char *label) {
    double _Complex a_times_v[3] = {0};
    double _Complex b_times_v[3] = {0};

    multiply_symmetric_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    multiply_symmetric_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        char real_message[128];
        char imag_message[128];
        const double _Complex residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_DBL(__real__ residual, 0.0, 5.0E-10, real_message);
        ASSERT_EQ_DBL(__imag__ residual, 0.0, 5.0E-10, imag_message);
    }
}

static void test_zsygvx_basic(void) {
    TEST_SUITE("zsygvx_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(4.0, 0.0)};
        int lda = 2;
        double _Complex b[4] = {make_zf(1.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(1.0, 0.0)};
        int ldb = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double _Complex z[4] = {0};
        int ldz = 2;
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[32] = {0.0};
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "zsygvx invalid itype");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(4.0, 0.0)};
        int lda = 2;
        double _Complex b[4] = {make_zf(1.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(1.0, 0.0)};
        int ldb = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double _Complex z[4] = {0};
        int ldz = 2;
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[32] = {0.0};
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -3, "zsygvx invalid range");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double _Complex b[9] = {0};
        int ldb = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[8] = {0.0};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zsygvx workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 24.0, 0.0, "zsygvx workspace query work");
        ASSERT_EQ_DBL(__imag__ work[0], 0.0, 0.0, "zsygvx workspace query imag");
        ASSERT_EQ_DBL(rwork[0], 6.0, 0.0, "zsygvx workspace query rwork");
    }

    TEST_CASE("Insufficient work returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(6.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(5.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_zf(1.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(2.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(1.0, 0.0)};
        int ldb = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[7] = {0};
        int lwork = 7;
        double rwork[8] = {0.0};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -20, "zsygvx insufficient work");
    }

    TEST_CASE("Range V returns eigenvalues inside the interval");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(6.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(5.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_zf(1.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(2.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(1.0, 0.0)};
        int ldb = 3;
        double vl = 2.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[24] = {0};
        int lwork = 24;
        double rwork[8] = {0.0};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zsygvx range V info");
        ASSERT_EQ_INT(m, 1, "zsygvx range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "zsygvx range V eigenvalue");
    }

    TEST_CASE("Range I returns selected B-orthonormal eigenvectors");
    {
        int itype = 1;
        char jobz = 'V';
        char range = 'I';
        char uplo = 'L';
        int n = 3;
        const double _Complex original_a[9] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                               make_zf(0.0, 0.0), make_zf(6.0, 0.0), make_zf(0.0, 0.0),
                                               make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(5.0, 0.0)};
        const double _Complex original_b[9] = {make_zf(1.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                               make_zf(0.0, 0.0), make_zf(2.0, 0.0), make_zf(0.0, 0.0),
                                               make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(1.0, 0.0)};
        double _Complex a[9] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(6.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(5.0, 0.0)};
        int lda = 3;
        double _Complex b[9] = {make_zf(1.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(2.0, 0.0), make_zf(0.0, 0.0),
                                make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(1.0, 0.0)};
        int ldb = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[24] = {0};
        int lwork = 24;
        double rwork[8] = {0.0};
        int iwork[8] = {0};
        int ifail[3] = {0};
        int info = 0;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zsygvx range I info");
        ASSERT_EQ_INT(m, 2, "zsygvx range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "zsygvx range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 4.0E-10, "zsygvx range I eigenvalue 1");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 0, "zsygvx vectors");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 1, "zsygvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, z, ldz, 0, 1, "zsygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 0, w[0], "zsygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 1, w[1], "zsygvx vectors");
    }
}

int main(void) {
    srand(42);
    test_zsygvx_basic();
    print_test_summary("zsygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
