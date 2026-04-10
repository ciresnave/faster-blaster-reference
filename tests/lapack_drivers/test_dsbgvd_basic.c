#include "../test_common.h"

#include <stddef.h>

extern void dsbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                    double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);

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
    ASSERT_EQ_DBL(inner, 1.0, 1.0E-12, message);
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
    ASSERT_EQ_DBL(inner, 0.0, 1.0E-12, message);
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
        double residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(residual, 0.0, 1.0E-12, message);
    }
}

static void test_dsbgvd_basic(void) {
    TEST_SUITE("dsbgvd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        int ka = 0;
        int kb = 0;
        double ab[2] = {2.0, 4.0};
        int ldab = 1;
        double bb[2] = {1.0, 1.0};
        int ldbb = 1;
        double w[2] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[16] = {0.0};
        int lwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dsbgvd invalid jobz");
    }

    TEST_CASE("Invalid ldbb returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int ka = 0;
        int kb = 0;
        double ab[2] = {2.0, 4.0};
        int ldab = 1;
        double bb[2] = {1.0, 1.0};
        int ldbb = 0;
        double w[2] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[16] = {0.0};
        int lwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -9, "dsbgvd invalid ldbb");
    }

    TEST_CASE("Insufficient workspace returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        double ab[3] = {2.0, 6.0, 5.0};
        int ldab = 1;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[36] = {0.0};
        int lwork = 36;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -14, "dsbgvd insufficient work");
    }

    TEST_CASE("Insufficient integer workspace returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        double ab[3] = {2.0, 6.0, 5.0};
        int ldab = 1;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[37] = {0.0};
        int lwork = 37;
        int iwork[17] = {0};
        int liwork = 17;
        int info = 0;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -16, "dsbgvd insufficient iwork");
    }

    TEST_CASE("Workspace query reports recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        double ab[3] = {2.0, 6.0, 5.0};
        int ldab = 1;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[1] = {0.0};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsbgvd workspace query info");
        ASSERT_EQ_DBL(work[0], 37.0, 1.0E-12, "dsbgvd workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 18, "dsbgvd workspace query liwork");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 0;
        int kb = 0;
        double ab[1] = {0.0};
        int ldab = 1;
        double bb[1] = {0.0};
        int ldbb = 1;
        double w[1] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[1] = {0.0};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsbgvd quick return info");
    }

    TEST_CASE("Eigenvalues and eigenvectors match the diagonal generalized problem");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        double original_a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        double original_b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        double ab[3] = {2.0, 6.0, 5.0};
        int ldab = 1;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double w[3] = {0.0};
        double z[9] = {0.0};
        int ldz = 3;
        double work[64] = {0.0};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsbgvd solve info");
        ASSERT_EQ_DBL(w[0], 2.0, 1.0E-12, "dsbgvd eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "dsbgvd eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 1.0E-12, "dsbgvd eigenvalue 2");
        assert_b_column_normalized(original_b, n, n, z, ldz, 0, "dsbgvd vectors");
        assert_b_column_normalized(original_b, n, n, z, ldz, 1, "dsbgvd vectors");
        assert_b_column_normalized(original_b, n, n, z, ldz, 2, "dsbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, n, z, ldz, 0, 1, "dsbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, n, z, ldz, 0, 2, "dsbgvd vectors");
        assert_b_columns_orthogonal(original_b, n, n, z, ldz, 1, 2, "dsbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 0, w[0], "dsbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 1, w[1], "dsbgvd vectors");
        assert_generalized_residual(original_a, original_b, n, n, z, ldz, 2, w[2], "dsbgvd vectors");
    }
}

int main(void) {
    srand(42);
    test_dsbgvd_basic();
    print_test_summary("dsbgvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
