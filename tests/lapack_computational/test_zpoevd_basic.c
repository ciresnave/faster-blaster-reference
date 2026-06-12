/* Deterministic tests for zpoevd_ compatibility alias. */
#include "../test_common.h"
#include <blas_reference.h>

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

static void test_zpoevd_basic(void) {
    TEST_SUITE("zpoevd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double w[2] = {0.0, 0.0};
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[32] = {0.0};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        zpoevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "zpoevd_ rejects invalid jobz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double w[3] = {0.0, 0.0, 0.0};
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[1] = {0.0};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        zpoevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zpoevd_ workspace query succeeds");
        ASSERT_TRUE((__real__ work[0]) >= 1.0, "zpoevd_ reports positive complex workspace");
        ASSERT_TRUE(rwork[0] >= 1.0, "zpoevd_ reports positive real workspace");
        ASSERT_TRUE(iwork[0] >= 1, "zpoevd_ reports positive integer workspace");
    }

    TEST_CASE("Computes 2x2 Hermitian eigendecomposition");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double w[2] = {0.0, 0.0};
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[32] = {0.0};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        zpoevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zpoevd_ computes eigenpairs");
        ASSERT_EQ_DBL(w[0], 1.0, 3.0E-10, "zpoevd_ smallest eigenvalue is 1");
        ASSERT_EQ_DBL(w[1], 3.0, 3.0E-10, "zpoevd_ largest eigenvalue is 3");
        assert_column_normalized(a, n, lda, 0, "zpoevd_");
        assert_column_normalized(a, n, lda, 1, "zpoevd_");
        assert_columns_orthogonal(a, n, lda, 0, 1, "zpoevd_");
    }
}

int main(void) {
    srand(42);
    test_zpoevd_basic();
    print_test_summary("zpoevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
