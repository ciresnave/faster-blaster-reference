/* Tests for cstegr_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void cstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);

static void assert_complex_column_normalized(const float _Complex *z, int n, int ldz, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        const float real = __real__ z[row + (column * ldz)];
        const float imag = __imag__ z[row + (column * ldz)];
        norm_sq += (real * real) + (imag * imag);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 1.0E-4F, message);
}

static void assert_complex_columns_orthogonal(const float _Complex *z, int n, int ldz, int left_col, int right_col,
                                              const char *label) {
    float dot_real = 0.0F;
    float dot_imag = 0.0F;
    char message_real[128];
    char message_imag[128];

    for (int row = 0; row < n; row++) {
        const float left_real = __real__ z[row + (left_col * ldz)];
        const float left_imag = __imag__ z[row + (left_col * ldz)];
        const float right_real = __real__ z[row + (right_col * ldz)];
        const float right_imag = __imag__ z[row + (right_col * ldz)];

        dot_real += (left_real * right_real) + (left_imag * right_imag);
        dot_imag += (left_real * right_imag) - (left_imag * right_real);
    }

    snprintf(message_real, sizeof(message_real), "%s columns %d and %d orthogonal real", label, left_col, right_col);
    snprintf(message_imag, sizeof(message_imag), "%s columns %d and %d orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_FLT(dot_real, 0.0F, 1.0E-4F, message_real);
    ASSERT_EQ_FLT(dot_imag, 0.0F, 1.0E-4F, message_imag);
}

static void assert_complex_tridiagonal_residual(const float *d, const float *e, int n, const float _Complex *z, int ldz,
                                                int column, float eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        float accum_real = d[row] * (__real__ z[row + (column * ldz)]);
        float accum_imag = d[row] * (__imag__ z[row + (column * ldz)]);
        char message_real[128];
        char message_imag[128];

        if (row > 0) {
            accum_real += e[row - 1] * (__real__ z[(row - 1) + (column * ldz)]);
            accum_imag += e[row - 1] * (__imag__ z[(row - 1) + (column * ldz)]);
        }
        if (row + 1 < n) {
            accum_real += e[row] * (__real__ z[(row + 1) + (column * ldz)]);
            accum_imag += e[row] * (__imag__ z[(row + 1) + (column * ldz)]);
        }

        snprintf(message_real, sizeof(message_real), "%s residual real row %d col %d", label, row, column);
        snprintf(message_imag, sizeof(message_imag), "%s residual imag row %d col %d", label, row, column);
        ASSERT_EQ_FLT(accum_real, eigenvalue * (__real__ z[row + (column * ldz)]), 1.5E-4F, message_real);
        ASSERT_EQ_FLT(accum_imag, eigenvalue * (__imag__ z[row + (column * ldz)]), 1.5E-4F, message_imag);
    }
}

static void test_cstegr_basic(void) {
    TEST_SUITE("cstegr_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char range = 'A';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        int isuppz[4] = {0};
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -1, "cstegr rejects invalid jobz");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -2, "cstegr rejects invalid range");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char jobz = 'N';
        char range = 'A';
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -3, "cstegr rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float _Complex z[2] = {0.0F};
        int ldz = 1;
        int isuppz[4] = {0};
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -14, "cstegr validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0.0F};
        int ldz = 3;
        int isuppz[6] = {0};
        float work[1] = {0.0F};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstegr workspace query info");
        ASSERT_EQ_FLT(work[0], 54.0F, 1.0E-5F, "cstegr workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 30, "cstegr workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = -1;
        float w[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -9;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstegr n=0 info");
        ASSERT_EQ_INT(m, 0, "cstegr n=0 m");
    }

    TEST_CASE("Range A with vectors returns full orthonormal spectrum and support");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0.0F};
        int ldz = 3;
        int isuppz[6] = {0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstegr full spectrum info");
        ASSERT_EQ_INT(m, 3, "cstegr full spectrum count");
        ASSERT_EQ_FLT(w[0], 1.0F, 1.0E-4F, "cstegr full spectrum eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 1.0E-4F, "cstegr full spectrum eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 1.0E-4F, "cstegr full spectrum eigenvalue 2");
        ASSERT_EQ_INT(isuppz[0], 1, "cstegr full spectrum support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "cstegr full spectrum support 0 end");
        ASSERT_EQ_INT(isuppz[2], 1, "cstegr full spectrum support 1 start");
        ASSERT_EQ_INT(isuppz[3], 2, "cstegr full spectrum support 1 end");
        ASSERT_EQ_INT(isuppz[4], 3, "cstegr full spectrum support 2 start");
        ASSERT_EQ_INT(isuppz[5], 3, "cstegr full spectrum support 2 end");
        assert_complex_column_normalized(z, n, ldz, 0, "cstegr full spectrum");
        assert_complex_column_normalized(z, n, ldz, 1, "cstegr full spectrum");
        assert_complex_column_normalized(z, n, ldz, 2, "cstegr full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstegr full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 2, "cstegr full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 1, 2, "cstegr full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "cstegr full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "cstegr full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "cstegr full spectrum");
        ASSERT_EQ_FLT(__imag__ z[8], 0.0F, 1.0E-5F, "cstegr singleton support imag is zero");
    }

    TEST_CASE("Range V with no vectors selects eigenvalues by interval");
    {
        char jobz = 'N';
        char range = 'V';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 1.5F;
        float vu = 4.5F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstegr range V info");
        ASSERT_EQ_INT(m, 1, "cstegr range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-4F, "cstegr range V eigenvalue");
    }

    TEST_CASE("Range I with vectors selects requested eigenpairs across blocks");
    {
        char jobz = 'V';
        char range = 'I';
        int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[6] = {0.0F};
        int ldz = 3;
        int isuppz[4] = {0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstegr range I info");
        ASSERT_EQ_INT(m, 2, "cstegr range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-4F, "cstegr range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 1.0E-4F, "cstegr range I eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "cstegr range I support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "cstegr range I support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "cstegr range I support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "cstegr range I support 1 end");
        assert_complex_column_normalized(z, n, ldz, 0, "cstegr range I");
        assert_complex_column_normalized(z, n, ldz, 1, "cstegr range I");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstegr range I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "cstegr range I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "cstegr range I");
        ASSERT_EQ_FLT(__real__ z[2], 0.0F, 1.0E-5F, "cstegr range I first vector zero outside block real");
        ASSERT_EQ_FLT(__imag__ z[5], 0.0F, 1.0E-5F, "cstegr range I singleton imag is zero");
    }
}

int main(void) {
    srand(42);
    test_cstegr_basic();
    print_test_summary("cstegr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
