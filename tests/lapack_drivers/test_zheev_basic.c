/* Deterministic tests for zheev_. */
#include "../test_common.h"

#include <math.h>

extern void zheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                   double _Complex *work, int *lwork, double *rwork, int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static double complex_abs_sq_d(double _Complex value) {
    const double real_part = __real__ value;
    const double imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static void assert_column_normalized(const double _Complex *a, int n, int lda, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];
    int row;

    for (row = 0; row < n; row++) {
        norm_sq += complex_abs_sq_d(a[row + (column * lda)]);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 3.0E-10, message);
}

static void assert_columns_orthogonal(const double _Complex *a, int n, int lda, int left_col, int right_col,
                                      const char *label) {
    double dot_real = 0.0;
    double dot_imag = 0.0;
    char real_message[128];
    char imag_message[128];
    int row;

    for (row = 0; row < n; row++) {
        const double _Complex left = a[row + (left_col * lda)];
        const double _Complex right = a[row + (right_col * lda)];
        const double left_real = __real__ left;
        const double left_imag = __imag__ left;
        const double right_real = __real__ right;
        const double right_imag = __imag__ right;

        dot_real += (left_real * right_real) + (left_imag * right_imag);
        dot_imag += (left_real * right_imag) - (left_imag * right_real);
    }

    snprintf(real_message, sizeof(real_message), "%s columns %d and %d orthogonal real", label, left_col, right_col);
    snprintf(imag_message, sizeof(imag_message), "%s columns %d and %d orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_DBL(dot_real, 0.0, 3.0E-10, real_message);
    ASSERT_EQ_DBL(dot_imag, 0.0, 3.0E-10, imag_message);
}

static void assert_hermitian_residual(const double _Complex *original_a, int n, int lda, const double _Complex *vectors,
                                      int column, double eigenvalue, const char *label) {
    int row;

    for (row = 0; row < n; row++) {
        double accum_real = 0.0;
        double accum_imag = 0.0;
        char real_message[128];
        char imag_message[128];
        int col;

        for (col = 0; col < n; col++) {
            const double _Complex matrix_value = original_a[row + (col * lda)];
            const double _Complex vector_value = vectors[col + (column * lda)];
            const double matrix_real = __real__ matrix_value;
            const double matrix_imag = __imag__ matrix_value;
            const double vector_real = __real__ vector_value;
            const double vector_imag = __imag__ vector_value;

            accum_real += (matrix_real * vector_real) - (matrix_imag * vector_imag);
            accum_imag += (matrix_real * vector_imag) + (matrix_imag * vector_real);
        }

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_DBL(accum_real, eigenvalue * (__real__ vectors[row + (column * lda)]), 4.0E-10, real_message);
        ASSERT_EQ_DBL(accum_imag, eigenvalue * (__imag__ vectors[row + (column * lda)]), 4.0E-10, imag_message);
    }
}

static void test_zheev_basic(void) {
    TEST_SUITE("zheev_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double w[2] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int info = 0;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -1, "zheev rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double w[2] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int info = 0;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -2, "zheev rejects invalid uplo");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 1;
        double w[2] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int info = 0;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -5, "zheev validates lda");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double w[2] = {0.0};
        double _Complex work[3] = {0};
        int lwork = 3;
        double rwork[8] = {0.0};
        int info = 0;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -8, "zheev validates lwork");
    }

    TEST_CASE("Workspace query returns recommended size");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double w[3] = {0.0};
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[10] = {0.0};
        int info = 0;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zheev workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 193.0, 1.0E-12, "zheev workspace query lwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        double _Complex a[1] = {make_cd(7.0, -2.0)};
        int lda = 1;
        double w[1] = {0.0};
        double _Complex work[1] = {0};
        int lwork = 1;
        double rwork[1] = {0.0};
        int info = -1;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zheev n=0 info");
    }

    TEST_CASE("1x1 returns the diagonal eigenvalue");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        double _Complex a[1] = {make_cd(5.0, 0.0)};
        int lda = 1;
        double w[1] = {0.0};
        double _Complex work[2] = {0};
        int lwork = 2;
        double rwork[3] = {0.0};
        int info = -1;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zheev 1x1 info");
        ASSERT_EQ_DBL(w[0], 5.0, 1.0E-12, "zheev 1x1 eigenvalue");
        ASSERT_EQ_DBL(__real__ a[0], 1.0, 1.0E-12, "zheev 1x1 eigenvector real");
        ASSERT_EQ_DBL(__imag__ a[0], 0.0, 1.0E-12, "zheev 1x1 eigenvector imag");
    }

    TEST_CASE("Jobz N returns sorted 2x2 eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double w[2] = {0.0, 0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int info = -1;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zheev 2x2 eigenvalue info");
        ASSERT_EQ_DBL(w[0], 1.0, 1.0E-12, "zheev smallest eigenvalue");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "zheev largest eigenvalue");
    }

    TEST_CASE("Jobz V returns orthonormal 2x2 eigenvectors");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        double _Complex original_a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 0.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double w[2] = {0.0, 0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int info = -1;

        zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zheev 2x2 eigenvector info");
        ASSERT_EQ_DBL(w[0], 1.0, 1.0E-12, "zheev vector smallest eigenvalue");
        ASSERT_EQ_DBL(w[1], 3.0, 1.0E-12, "zheev vector largest eigenvalue");
        assert_column_normalized(a, n, lda, 0, "zheev");
        assert_column_normalized(a, n, lda, 1, "zheev");
        assert_columns_orthogonal(a, n, lda, 0, 1, "zheev");
        assert_hermitian_residual(original_a, n, lda, a, 0, w[0], "zheev");
        assert_hermitian_residual(original_a, n, lda, a, 1, w[1], "zheev");
    }
}

int main(void) {
    srand(42);
    test_zheev_basic();
    print_test_summary("zheev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
