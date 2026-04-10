#include "../test_common.h"

#include <stddef.h>

extern void dspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl,
                    double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work,
                    int *iwork, int *ifail, int *info);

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

static void test_dspgvx_basic(void) {
    TEST_SUITE("dspgvx_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        double ap[3] = {2.0, 0.0, 4.0};
        double bp[3] = {1.0, 0.0, 1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[16] = {0.0};
        int iwork[16] = {0};
        int ifail[2] = {0};
        int info = 0;

        dspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, -1, "dspgvx invalid itype");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        double ap[3] = {2.0, 0.0, 4.0};
        double bp[3] = {1.0, 0.0, 1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[16] = {0.0};
        int iwork[16] = {0};
        int ifail[2] = {0};
        int info = 0;

        dspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, -3, "dspgvx invalid range");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[6] = {0.0};
        int ldz = 2;
        double work[24] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, -16, "dspgvx invalid ldz");
    }

    TEST_CASE("Range V returns eigenvalues inside the interval");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double vl = 2.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[24] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "dspgvx range V info");
        ASSERT_EQ_INT(m, 1, "dspgvx range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "dspgvx range V eigenvalue");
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
        double ap[6] = {2.0, 0.0, 0.0, 6.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 0.0, 2.0, 0.0, 1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[24] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "dspgvx range I info");
        ASSERT_EQ_INT(m, 2, "dspgvx range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "dspgvx range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 4.0E-10, "dspgvx range I eigenvalue 1");
        assert_b_column_normalized(original_b, n, n, z, ldz, 0, "dspgvx vectors");
        assert_b_column_normalized(original_b, n, n, z, ldz, 1, "dspgvx vectors");
        assert_b_columns_orthogonal(original_b, n, n, z, ldz, 0, 1, "dspgvx vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 0, w[0], "dspgvx vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 1, w[1], "dspgvx vectors");
    }
}

int main(void) {
    srand(42);
    test_dspgvx_basic();
    print_test_summary("dspgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}