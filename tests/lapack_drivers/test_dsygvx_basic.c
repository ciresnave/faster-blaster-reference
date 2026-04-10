#include "../test_common.h"

#include <math.h>
#include <stddef.h>

extern void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                    double *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                    double *z, int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);

static void multiply_symmetric_vector(const double *a, int n, int lda, const double *vector, double *result) {
    int row;

    for (row = 0; row < n; row++) {
        double accum = 0.0;
        int col;

        for (col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void assert_b_column_normalized(const double *b, int n, int ldb, const double *vectors, int ldv, int column,
                                       const char *label) {
    double b_times_v[3] = {0.0};
    double inner = 0.0;
    char message[128];
    int row;

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += vectors[row + (column * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s column %d B-normalized", label, column);
    ASSERT_EQ_DBL(inner, 1.0, 4.0E-10, message);
}

static void assert_b_columns_orthogonal(const double *b, int n, int ldb, const double *vectors, int ldv, int left_col,
                                        int right_col, const char *label) {
    double b_times_v[3] = {0.0};
    double inner = 0.0;
    char message[128];
    int row;

    multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        inner += vectors[row + (left_col * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d B-orthogonal", label, left_col, right_col);
    ASSERT_EQ_DBL(inner, 0.0, 4.0E-10, message);
}

static void assert_generalized_residual(const double *a, const double *b, int n, int lda, const double *vectors,
                                        int ldv, int column, double eigenvalue, const char *label) {
    double a_times_v[3] = {0.0};
    double b_times_v[3] = {0.0};
    int row;

    multiply_symmetric_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    multiply_symmetric_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (row = 0; row < n; row++) {
        char message[128];
        const double residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(residual, 0.0, 5.0E-10, message);
    }
}

static void test_dsygvx_basic(void) {
    TEST_SUITE("dsygvx_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double b[4] = {1.0, 0.0, 0.0, 1.0};
        int ldb = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[32] = {0.0};
        int lwork = 32;
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        dsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "dsygvx invalid itype");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 0.0, 0.0, 4.0};
        int lda = 2;
        double b[4] = {1.0, 0.0, 0.0, 1.0};
        int ldb = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[32] = {0.0};
        int lwork = 32;
        int iwork[32] = {0};
        int ifail[2] = {0};
        int info = 0;

        dsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "dsygvx invalid range");
    }

    TEST_CASE("Insufficient work returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[7] = {0.0};
        int lwork = 7;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "dsygvx insufficient work");
    }

    TEST_CASE("Range V returns eigenvalues inside the interval");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double vl = 2.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 1;
        double work[64] = {0.0};
        int lwork = 64;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsygvx range V info");
        ASSERT_EQ_INT(m, 1, "dsygvx range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "dsygvx range V eigenvalue");
    }

    TEST_CASE("Range I returns selected B-orthonormal eigenvectors");
    {
        int itype = 1;
        char jobz = 'V';
        char range = 'I';
        char uplo = 'L';
        int n = 3;
        const double original_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        const double original_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[64] = {0.0};
        int lwork = 64;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsygvx range I info");
        ASSERT_EQ_INT(m, 2, "dsygvx range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "dsygvx range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 4.0E-10, "dsygvx range I eigenvalue 1");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 0, "dsygvx vectors");
        assert_b_column_normalized(original_b, n, ldb, z, ldz, 1, "dsygvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldb, z, ldz, 0, 1, "dsygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 0, w[0], "dsygvx vectors");
        assert_generalized_residual(original_a, original_b, n, lda, z, ldz, 1, w[1], "dsygvx vectors");
    }
}

int main(void) {
    srand(42);
    test_dsygvx_basic();
    print_test_summary("dsygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}