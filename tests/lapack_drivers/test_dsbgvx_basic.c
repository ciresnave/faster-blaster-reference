#include "../test_common.h"

#include <math.h>
#include <stddef.h>

extern void dsbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
                    int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                    double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);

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

    multiply_symmetric_vector(b, n, ldb, &vectors[(ptrdiff_t)column * ldv], b_times_v);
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

    multiply_symmetric_vector(b, n, ldb, &vectors[(ptrdiff_t)right_col * ldv], b_times_v);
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

    multiply_symmetric_vector(a, n, lda, &vectors[(ptrdiff_t)column * ldv], a_times_v);
    multiply_symmetric_vector(b, n, lda, &vectors[(ptrdiff_t)column * ldv], b_times_v);
    for (row = 0; row < n; row++) {
        char message[128];
        const double residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(residual, 0.0, 5.0E-10, message);
    }
}

static void test_dsbgvx_basic(void) {
    TEST_SUITE("dsbgvx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 1;
        int kb = 0;
        double ab[4] = {0.0};
        int ldab = 2;
        double bb[2] = {0.0};
        int ldbb = 1;
        double q[4] = {0.0};
        int ldq = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[4] = {0.0};
        int ldz = 1;
        double work[6] = {0.0};
        int iwork[10] = {0};
        int ifail[2] = {0};
        int info = 0;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "dsbgvx rejects invalid range");
    }

    TEST_CASE("Invalid ldq returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0};
        int ldab = 2;
        double bb[3] = {0.0};
        int ldbb = 1;
        double q[6] = {0.0};
        int ldq = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[9] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -12, "dsbgvx validates ldq");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0};
        int ldab = 2;
        double bb[3] = {0.0};
        int ldbb = 1;
        double q[9] = {0.0};
        int ldq = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[6] = {0.0};
        int ldz = 2;
        double work[9] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -21, "dsbgvx validates ldz");
    }

    TEST_CASE("Invalid value range returns argument error");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0};
        int ldab = 2;
        double bb[3] = {0.0};
        int ldbb = 1;
        double q[3] = {0.0};
        int ldq = 1;
        double vl = 4.0;
        double vu = 3.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[3] = {0.0};
        int ldz = 1;
        double work[9] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -14, "dsbgvx validates value range");
    }

    TEST_CASE("Invalid index range returns argument errors");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0};
        int ldab = 2;
        double bb[3] = {0.0};
        int ldbb = 1;
        double q[3] = {0.0};
        int ldq = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 2;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[3] = {0.0};
        int ldz = 1;
        double work[9] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -15, "dsbgvx validates il");

        il = 2;
        iu = 1;
        info = 0;
        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -16, "dsbgvx validates iu");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 0;
        int ka = 1;
        int kb = 0;
        double ab[1] = {9.0};
        int ldab = 2;
        double bb[1] = {3.0};
        int ldbb = 1;
        double q[1] = {0.0};
        int ldq = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = -1;
        double w[1] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = -1;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsbgvx n=0 info");
        ASSERT_EQ_INT(m, 0, "dsbgvx n=0 m");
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
        double ab[6] = {0.0, 2.0, sqrt_two, 4.0, 0.0, 5.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double q[3] = {0.0};
        int ldq = 1;
        double vl = 1.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[3] = {0.0};
        int ldz = 1;
        double work[9] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = 0;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsbgvx range V info");
        ASSERT_EQ_INT(m, 1, "dsbgvx range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "dsbgvx range V eigenvalue");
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
        const double original_a[9] = {2.0, sqrt_two, 0.0, sqrt_two, 4.0, 0.0, 0.0, 0.0, 5.0};
        const double original_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double ab[6] = {2.0, sqrt_two, 4.0, 0.0, 5.0, 0.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double q[9] = {0.0};
        int ldq = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[9] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dsbgvx range I info");
        ASSERT_EQ_INT(m, 2, "dsbgvx range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 4.0E-10, "dsbgvx range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 4.0E-10, "dsbgvx range I eigenvalue 1");
        ASSERT_EQ_INT(ifail[0], 0, "dsbgvx range I ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "dsbgvx range I ifail 1");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 0, "dsbgvx vectors");
        assert_b_column_normalized(original_b, n, ldz, z, ldz, 1, "dsbgvx vectors");
        assert_b_columns_orthogonal(original_b, n, ldz, z, ldz, 0, 1, "dsbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 0, w[0], "dsbgvx vectors");
        assert_generalized_residual(original_a, original_b, n, ldz, z, ldz, 1, w[1], "dsbgvx vectors");
    }
}

int main(void) {
    srand(42);
    test_dsbgvx_basic();
    print_test_summary("dsbgvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
