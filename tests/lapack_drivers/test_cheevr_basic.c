/* Tests for cheevr_ */
#include "../test_common.h"

#include <math.h>

extern void cheevr_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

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

static void test_cheevr_basic(void) {
    TEST_SUITE("cheevr_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        int isuppz[6] = {0};
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        cheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "cheevr rejects invalid range");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        int isuppz[6] = {0};
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        cheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -15, "cheevr validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        int isuppz[6] = {0};
        float _Complex work[1] = {0};
        int lwork = -1;
        float rwork[1] = {0.0F};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        cheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cheevr workspace query info");
        ASSERT_TRUE((__real__ work[0]) >= 1.0F, "cheevr workspace query lwork");
        ASSERT_TRUE(rwork[0] >= 1.0F, "cheevr workspace query lrwork");
        ASSERT_TRUE(iwork[0] >= 1, "cheevr workspace query liwork");
    }

    TEST_CASE("Range I selects requested eigenvalues");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F),  make_cf(0.0F, 0.0F),
                               make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),  make_cf(5.0F, 0.0F)};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        int isuppz[6] = {0};
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        cheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cheevr range I info");
        ASSERT_EQ_INT(m, 2, "cheevr range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 3.0E-4F, "cheevr range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 3.0E-4F, "cheevr range I eigenvalue 1");
    }

    TEST_CASE("Range V with vectors returns selected normalized eigenvector");
    {
        char jobz = 'V';
        char range = 'V';
        char uplo = 'L';
        int n = 3;
        const float _Complex original_a[9] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F),  make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),  make_cf(5.0F, 0.0F)};
        float _Complex a[9] = {make_cf(2.0F, 0.0F),  make_cf(0.0F, -1.0F), make_cf(0.0F, 0.0F),
                               make_cf(8.0F, -3.0F), make_cf(2.0F, 0.0F),  make_cf(0.0F, 0.0F),
                               make_cf(-4.0F, 1.0F), make_cf(9.0F, -2.0F), make_cf(5.0F, 0.0F)};
        int lda = 3;
        float vl = 2.5F;
        float vu = 3.5F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        int isuppz[6] = {0};
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        cheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cheevr range V info");
        ASSERT_EQ_INT(m, 1, "cheevr range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 3.0E-4F, "cheevr range V eigenvalue");
        assert_column_normalized(z, n, ldz, 0, "cheevr range V");
        assert_hermitian_residual(original_a, n, lda, z, 0, w[0], "cheevr range V");
    }
}

int main(void) {
    srand(42);
    test_cheevr_basic();
    print_test_summary("cheevr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
