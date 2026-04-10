/* Tests for chpev_ */
#include "../test_common.h"

#include <math.h>

extern void chpev_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
                   float _Complex *work, float *rwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static float complex_abs_sq_f(float _Complex value) {
    return ((__real__ value) * (__real__ value)) + ((__imag__ value) * (__imag__ value));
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
            accum_real += ((__real__ matrix_value) * (__real__ vector_value)) -
                          ((__imag__ matrix_value) * (__imag__ vector_value));
            accum_imag += ((__real__ matrix_value) * (__imag__ vector_value)) +
                          ((__imag__ matrix_value) * (__real__ vector_value));
        }

        snprintf(real_message, sizeof(real_message), "%s residual row %d real", label, row);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d imag", label, row);
        ASSERT_EQ_FLT(accum_real, eigenvalue * (__real__ vectors[row + (column * lda)]), 4.0E-4F, real_message);
        ASSERT_EQ_FLT(accum_imag, eigenvalue * (__imag__ vectors[row + (column * lda)]), 4.0E-4F, imag_message);
    }
}

static void test_chpev_basic(void) {
    TEST_SUITE("chpev_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {0};
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[16] = {0.0F};
        int info = 0;

        chpev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(info, -1, "chpev rejects invalid jobz");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {0};
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        float _Complex work[16] = {0};
        float rwork[16] = {0.0F};
        int info = 0;

        chpev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(info, -7, "chpev validates ldz");
    }

    TEST_CASE("N equals zero quick return");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        float _Complex ap[1] = {0};
        float w[1] = {7.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[1] = {0};
        float rwork[1] = {0.0F};
        int info = -1;

        chpev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "chpev quick return info");
        ASSERT_EQ_FLT(w[0], 7.0F, 1.0E-5F, "chpev quick return leaves output");
    }

    TEST_CASE("Upper packed input returns eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(2.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),  make_cf(5.0F, 0.0F)};
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[16] = {0.0F};
        int info = 0;

        chpev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "chpev upper packed info");
        ASSERT_EQ_FLT(w[0], 1.0F, 3.0E-4F, "chpev upper packed eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 3.0E-4F, "chpev upper packed eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 3.0E-4F, "chpev upper packed eigenvalue 2");
    }

    TEST_CASE("Lower packed input returns normalized eigenvectors");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        const float _Complex original_a[9] = {make_cf(2.0F, 0.0F),  make_cf(0.0F, 1.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, -1.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F),  make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex ap[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 1.0F), make_cf(0.0F, 0.0F),
                                make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[16] = {0.0F};
        int info = 0;

        chpev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "chpev lower packed info");
        ASSERT_EQ_FLT(w[0], 1.0F, 3.0E-4F, "chpev lower packed eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 3.0E-4F, "chpev lower packed eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 3.0E-4F, "chpev lower packed eigenvalue 2");
        assert_column_normalized(z, n, ldz, 0, "chpev lower packed");
        assert_column_normalized(z, n, ldz, 1, "chpev lower packed");
        assert_column_normalized(z, n, ldz, 2, "chpev lower packed");
        assert_hermitian_residual(original_a, n, ldz, z, 0, w[0], "chpev lower packed");
        assert_hermitian_residual(original_a, n, ldz, z, 1, w[1], "chpev lower packed");
        assert_hermitian_residual(original_a, n, ldz, z, 2, w[2], "chpev lower packed");
    }
}

int main(void) {
    srand(42);
    test_chpev_basic();
    print_test_summary("chpev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
