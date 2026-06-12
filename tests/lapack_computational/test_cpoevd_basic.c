/* Deterministic tests for cpoevd_ compatibility alias. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static float complex_abs_sq_f(float _Complex value) {
    const float real_part = __real__ value;
    const float imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static void assert_column_normalized(const float _Complex *a, int n, int lda, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];
    int row;

    for (row = 0; row < n; row++) {
        norm_sq += complex_abs_sq_f(a[row + (column * lda)]);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 3.0E-4F, message);
}

static void assert_columns_orthogonal(const float _Complex *a, int n, int lda, int left_col, int right_col,
                                      const char *label) {
    float dot_real = 0.0F;
    float dot_imag = 0.0F;
    char real_message[128];
    char imag_message[128];
    int row;

    for (row = 0; row < n; row++) {
        const float _Complex left = a[row + (left_col * lda)];
        const float _Complex right = a[row + (right_col * lda)];
        const float left_real = __real__ left;
        const float left_imag = __imag__ left;
        const float right_real = __real__ right;
        const float right_imag = __imag__ right;

        dot_real += (left_real * right_real) + (left_imag * right_imag);
        dot_imag += (left_real * right_imag) - (left_imag * right_real);
    }

    snprintf(real_message, sizeof(real_message), "%s columns %d and %d orthogonal real", label, left_col, right_col);
    snprintf(imag_message, sizeof(imag_message), "%s columns %d and %d orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_FLT(dot_real, 0.0F, 3.0E-4F, real_message);
    ASSERT_EQ_FLT(dot_imag, 0.0F, 3.0E-4F, imag_message);
}

static void test_cpoevd_basic(void) {
    TEST_SUITE("cpoevd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F)};
        int lda = 2;
        float w[2] = {0.0F};
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[32] = {0.0F};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        cpoevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "cpoevd_ rejects invalid jobz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float w[3] = {0.0F};
        float _Complex work[1] = {0};
        int lwork = -1;
        float rwork[1] = {0.0F};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        cpoevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cpoevd_ workspace query succeeds");
        ASSERT_TRUE((__real__ work[0]) >= 1.0F, "cpoevd_ reports positive complex workspace");
        ASSERT_TRUE(rwork[0] >= 1.0F, "cpoevd_ reports positive real workspace");
        ASSERT_TRUE(iwork[0] >= 1, "cpoevd_ reports positive integer workspace");
    }

    TEST_CASE("Computes 2x2 Hermitian eigendecomposition");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F)};
        int lda = 2;
        float w[2] = {0.0F, 0.0F};
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[32] = {0.0F};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        cpoevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cpoevd_ computes eigenpairs");
        ASSERT_EQ_FLT(w[0], 1.0F, 3.0E-4F, "cpoevd_ smallest eigenvalue is 1");
        ASSERT_EQ_FLT(w[1], 3.0F, 3.0E-4F, "cpoevd_ largest eigenvalue is 3");
        assert_column_normalized(a, n, lda, 0, "cpoevd_");
        assert_column_normalized(a, n, lda, 1, "cpoevd_");
        assert_columns_orthogonal(a, n, lda, 0, 1, "cpoevd_");
    }
}

int main(void) {
    srand(42);
    test_cpoevd_basic();
    print_test_summary("cpoevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
