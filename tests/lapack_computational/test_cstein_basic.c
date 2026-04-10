/* Tests for cstein_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void cstein_(int *n, const float *d, const float *e, int *m, const float *w, const int *iblock,
                    const int *isplit, float _Complex *z, int *ldz, float *work, int *iwork, int *ifail, int *info);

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

static void test_cstein_basic(void) {
    TEST_SUITE("cstein_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        int m = 0;
        float w[1] = {0.0F};
        int iblock[1] = {0};
        int isplit[1] = {0};
        float _Complex z[1] = {0.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int ifail[1] = {0};
        int info = 0;

        cstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -1, "cstein_ rejects negative n");
    }

    TEST_CASE("Invalid m returns argument error");
    {
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        int m = 3;
        float w[2] = {1.0F, 3.0F};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        float _Complex z[6] = {0.0F};
        int ldz = 2;
        float work[10] = {0.0F};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        cstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -4, "cstein_ validates m");
    }

    TEST_CASE("Invalid ldz returns argument error");
    {
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        int m = 2;
        float w[2] = {1.0F, 3.0F};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        float _Complex z[2] = {0.0F};
        int ldz = 1;
        float work[10] = {0.0F};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        cstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, "cstein_ validates ldz");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        int m = 0;
        float w[1] = {789.0F};
        int iblock[1] = {0};
        int isplit[1] = {0};
        float _Complex z[1] = {10.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int ifail[1] = {7};
        int info = -3;

        cstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "cstein_ n=0 info");
    }

    TEST_CASE("Computes orthonormal complex eigenvectors for block ordered spectrum");
    {
        int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        int m = 3;
        float w[3] = {1.0F, 3.0F, 5.0F};
        int iblock[3] = {1, 1, 2};
        int isplit[3] = {2, 3, 0};
        float _Complex z[9] = {0.0F};
        int ldz = 3;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[3] = {0, 0, 0};
        int info = 0;

        cstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "cstein_ full spectrum info");
        ASSERT_EQ_INT(ifail[0], 0, "cstein_ full spectrum ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "cstein_ full spectrum ifail 1");
        ASSERT_EQ_INT(ifail[2], 0, "cstein_ full spectrum ifail 2");

        assert_complex_column_normalized(z, n, ldz, 0, "cstein_ full spectrum");
        assert_complex_column_normalized(z, n, ldz, 1, "cstein_ full spectrum");
        assert_complex_column_normalized(z, n, ldz, 2, "cstein_ full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstein_ full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 2, "cstein_ full spectrum");
        assert_complex_columns_orthogonal(z, n, ldz, 1, 2, "cstein_ full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "cstein_ full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "cstein_ full spectrum");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "cstein_ full spectrum");
        ASSERT_EQ_FLT(__real__ z[2], 0.0F, 1.0E-5F, "cstein_ block 1 vector has zero third row real");
        ASSERT_EQ_FLT(__imag__ z[2], 0.0F, 1.0E-5F, "cstein_ block 1 vector has zero third row imag");
        ASSERT_EQ_FLT(__imag__ z[8], 0.0F, 1.0E-5F, "cstein_ singleton block imag is zero");
        ASSERT_EQ_FLT(fabsf(__real__ z[8]), 1.0F, 1.0E-5F, "cstein_ singleton block magnitude");
    }

    TEST_CASE("Computes selected complex eigenvectors across split blocks");
    {
        int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        int m = 2;
        float w[2] = {3.0F, 5.0F};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        float _Complex z[6] = {0.0F};
        int ldz = 3;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        cstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "cstein_ split selection info");
        ASSERT_EQ_INT(ifail[0], 0, "cstein_ split selection ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "cstein_ split selection ifail 1");

        assert_complex_column_normalized(z, n, ldz, 0, "cstein_ split selection");
        assert_complex_column_normalized(z, n, ldz, 1, "cstein_ split selection");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstein_ split selection");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "cstein_ split selection");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "cstein_ split selection");
        ASSERT_EQ_FLT(__real__ z[2], 0.0F, 1.0E-5F, "cstein_ split first vector zero outside its block real");
        ASSERT_EQ_FLT(__imag__ z[2], 0.0F, 1.0E-5F, "cstein_ split first vector zero outside its block imag");
        ASSERT_EQ_FLT(__real__ z[3], 0.0F, 1.0E-5F, "cstein_ singleton block first row zero");
        ASSERT_EQ_FLT(__imag__ z[5], 0.0F, 1.0E-5F, "cstein_ singleton block imag is zero");
        ASSERT_EQ_FLT(fabsf(__real__ z[5]), 1.0F, 1.0E-5F, "cstein_ singleton block third row magnitude");
    }
}

int main(void) {
    srand(42);
    test_cstein_basic();
    print_test_summary("cstein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
