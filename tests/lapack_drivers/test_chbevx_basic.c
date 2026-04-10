/* Tests for chbevx_ */
#include "../test_common.h"

#include <math.h>

extern void chbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
                    float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
                    float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail,
                    int *info);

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

static void test_chbevx_basic(void) {
    TEST_SUITE("chbevx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex q[9] = {0};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[32] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "chbevx rejects invalid range");
    }

    TEST_CASE("Invalid ldq returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex q[3] = {0};
        int ldq = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[32] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "chbevx validates ldq");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex q[9] = {0};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        float _Complex work[16] = {0};
        float rwork[32] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        chbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -18, "chbevx validates ldz");
    }

    TEST_CASE("Range I selects requested eigenvalues");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        float _Complex ab[6] = {make_cf(0.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F),
                                make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        int ldab = 2;
        float _Complex q[9] = {0};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[32] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        chbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "chbevx range I info");
        ASSERT_EQ_INT(m, 2, "chbevx range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 3.0E-4F, "chbevx range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 3.0E-4F, "chbevx range I eigenvalue 1");
    }

    TEST_CASE("Range V with vectors returns selected normalized eigenvector");
    {
        char jobz = 'V';
        char range = 'V';
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        const float _Complex original_a[9] = {make_cf(2.0F, 0.0F),  make_cf(0.0F, 1.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, -1.0F), make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F),
                                              make_cf(0.0F, 0.0F),  make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F)};
        float _Complex ab[6] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F),
                                make_cf(0.0F, 0.0F), make_cf(5.0F, 0.0F), make_cf(0.0F, 0.0F)};
        int ldab = 2;
        float _Complex q[9] = {0};
        int ldq = 3;
        float vl = 2.5F;
        float vu = 3.5F;
        int il = 1;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[32] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        chbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "chbevx range V info");
        ASSERT_EQ_INT(m, 1, "chbevx range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 3.0E-4F, "chbevx range V eigenvalue");
        assert_column_normalized(z, n, ldz, 0, "chbevx range V");
        assert_hermitian_residual(original_a, n, ldz, z, 0, w[0], "chbevx range V");
    }
}

int main(void) {
    srand(42);
    test_chbevx_basic();
    print_test_summary("chbevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
