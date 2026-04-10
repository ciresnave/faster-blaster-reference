/* Tests for cheevd_ */
#include "../test_common.h"

#include <math.h>

extern void cheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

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

static void assert_hermitian_residual(const float _Complex *original_a, int n, int lda, const float _Complex *vectors,
                                      int column, float eigenvalue, const char *label) {
    int row;

    for (row = 0; row < n; row++) {
        float accum_real = 0.0F;
        float accum_imag = 0.0F;
        char real_message[128];
        char imag_message[128];
        int col;

        for (col = 0; col < n; col++) {
            const float _Complex matrix_value = original_a[row + (col * lda)];
            const float _Complex vector_value = vectors[col + (column * lda)];
            const float matrix_real = __real__ matrix_value;
            const float matrix_imag = __imag__ matrix_value;
            const float vector_real = __real__ vector_value;
            const float vector_imag = __imag__ vector_value;

            accum_real += (matrix_real * vector_real) - (matrix_imag * vector_imag);
            accum_imag += (matrix_real * vector_imag) + (matrix_imag * vector_real);
        }

        snprintf(real_message, sizeof(real_message), "%s residual row %d col %d real", label, row, column);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d col %d imag", label, row, column);
        ASSERT_EQ_FLT(accum_real, eigenvalue * (__real__ vectors[row + (column * lda)]), 4.0E-4F, real_message);
        ASSERT_EQ_FLT(accum_imag, eigenvalue * (__imag__ vectors[row + (column * lda)]), 4.0E-4F, imag_message);
    }
}

static void test_cheevd_basic(void) {
    TEST_SUITE("cheevd_ basic");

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

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "cheevd rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        char jobz = 'N';
        char uplo = 'X';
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

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "cheevd rejects invalid uplo");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F)};
        int lda = 1;
        float w[2] = {0.0F};
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[32] = {0.0F};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -5, "cheevd validates lda");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float w[3] = {0.0F};
        float _Complex work[3] = {0};
        int lwork = 3;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = 0;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -8, "cheevd validates lwork");
    }

    TEST_CASE("Insufficient lrwork returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float w[3] = {0.0F};
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[8] = {0.0F};
        int lrwork = 8;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -10, "cheevd validates lrwork");
    }

    TEST_CASE("Insufficient liwork returns argument error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float w[3] = {0.0F};
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[64] = {0.0F};
        int lrwork = 64;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -12, "cheevd validates liwork");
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

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cheevd workspace query info");
        ASSERT_EQ_FLT(__real__ work[0], 15.0F, 1.0E-5F, "cheevd workspace query lwork");
        ASSERT_EQ_FLT(rwork[0], 34.0F, 1.0E-5F, "cheevd workspace query lrwork");
        ASSERT_EQ_INT(iwork[0], 18, "cheevd workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        float _Complex a[1] = {make_cf(123.0F, -7.0F)};
        int lda = 1;
        float w[1] = {0.0F};
        float _Complex work[1] = {0};
        int lwork = 1;
        float rwork[1] = {0.0F};
        int lrwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cheevd n=0 info");
    }

    TEST_CASE("Jobz N returns sorted eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F),  make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),  make_cf(5.0F, 0.0F)};
        int lda = 3;
        float w[3] = {0.0F};
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cheevd eigenvalues info");
        ASSERT_EQ_FLT(w[0], 1.0F, 3.0E-4F, "cheevd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 3.0E-4F, "cheevd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 3.0E-4F, "cheevd eigenvalue 2");
    }

    TEST_CASE("Jobz V returns orthonormal eigenvectors from lower triangle input");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        const float _Complex original_a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F),  make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),  make_cf(5.0F, 0.0F)};
        float _Complex a[9] = {make_cf(2.0F, 0.0F),   make_cf(0.0F, -1.0F), make_cf(0.0F, 0.0F),
                               make_cf(13.0F, -9.0F), make_cf(2.0F, 0.0F),  make_cf(0.0F, 0.0F),
                               make_cf(-5.0F, 2.0F),  make_cf(7.0F, -4.0F), make_cf(5.0F, 0.0F)};
        int lda = 3;
        float w[3] = {0.0F};
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cheevd vectors info");
        ASSERT_EQ_FLT(w[0], 1.0F, 3.0E-4F, "cheevd vectors eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 3.0E-4F, "cheevd vectors eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 3.0E-4F, "cheevd vectors eigenvalue 2");
        assert_column_normalized(a, n, lda, 0, "cheevd vectors");
        assert_column_normalized(a, n, lda, 1, "cheevd vectors");
        assert_column_normalized(a, n, lda, 2, "cheevd vectors");
        assert_columns_orthogonal(a, n, lda, 0, 1, "cheevd vectors");
        assert_columns_orthogonal(a, n, lda, 0, 2, "cheevd vectors");
        assert_columns_orthogonal(a, n, lda, 1, 2, "cheevd vectors");
        assert_hermitian_residual(original_a, n, lda, a, 0, w[0], "cheevd vectors");
        assert_hermitian_residual(original_a, n, lda, a, 1, w[1], "cheevd vectors");
        assert_hermitian_residual(original_a, n, lda, a, 2, w[2], "cheevd vectors");
    }
}

int main(void) {
    srand(42);
    test_cheevd_basic();
    print_test_summary("cheevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
