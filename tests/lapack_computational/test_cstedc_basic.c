/* Tests for cstedc_ */
#include "../test_common.h"

#include <stdio.h>

extern void cstedc_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float _Complex *work,
                    int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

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
        ASSERT_EQ_FLT(accum_real, eigenvalue * (__real__ z[row + (column * ldz)]), 1.0E-4F, message_real);
        ASSERT_EQ_FLT(accum_imag, eigenvalue * (__imag__ z[row + (column * ldz)]), 1.0E-4F, message_imag);
    }
}

static void test_cstedc_basic(void) {
    TEST_SUITE("cstedc_ basic");

    TEST_CASE("Invalid compz returns argument error");
    {
        char compz = 'X';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        float _Complex work[4] = {0.0F};
        int lwork = 4;
        float rwork[40] = {0.0F};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "cstedc rejects invalid compz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char compz = 'N';
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex z[1] = {0.0F};
        int ldz = 1;
        float _Complex work[1] = {0.0F};
        int lwork = 1;
        float rwork[1] = {0.0F};
        int lrwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "cstedc rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[2] = {0.0F};
        int ldz = 1;
        float _Complex work[4] = {0.0F};
        int lwork = 4;
        float rwork[40] = {0.0F};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -6, "cstedc validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char compz = 'I';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float _Complex z[9] = {0.0F};
        int ldz = 3;
        float _Complex work[1] = {0.0F};
        int lwork = -1;
        float rwork[1] = {0.0F};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstedc workspace query info");
        ASSERT_EQ_FLT(__real__ work[0], 9.0F, 1.0E-5F, "cstedc workspace query lwork");
        ASSERT_EQ_FLT(rwork[0], 81.0F, 1.0E-5F, "cstedc workspace query lrwork");
        ASSERT_EQ_INT(iwork[0], 24, "cstedc workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char compz = 'N';
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        float _Complex z[1] = {0.0F};
        int ldz = 1;
        float _Complex work[1] = {0.0F};
        int lwork = 1;
        float rwork[1] = {0.0F};
        int lrwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -9;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstedc n=0 info");
    }

    TEST_CASE("Compz I returns real orthonormal eigenbasis in complex storage");
    {
        char compz = 'I';
        int n = 2;
        const float diag[2] = {2.0F, 2.0F};
        const float offdiag[1] = {1.0F};
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        float _Complex work[4] = {0.0F};
        int lwork = 4;
        float rwork[40] = {0.0F};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstedc compz I info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "cstedc compz I eigenvalue 0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "cstedc compz I eigenvalue 1");
        assert_complex_column_normalized(z, n, ldz, 0, "cstedc compz I");
        assert_complex_column_normalized(z, n, ldz, 1, "cstedc compz I");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstedc compz I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "cstedc compz I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "cstedc compz I");
        ASSERT_EQ_FLT(__imag__ z[0], 0.0F, 1.0E-5F, "cstedc compz I imag 0");
        ASSERT_EQ_FLT(__imag__ z[3], 0.0F, 1.0E-5F, "cstedc compz I imag 3");
    }

    TEST_CASE("Compz V multiplies existing complex basis by real eigenvectors");
    {
        char compz = 'V';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldz = 2;
        float _Complex work[4] = {0.0F};
        int lwork = 4;
        float rwork[40] = {0.0F};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstedc compz V info");
        assert_complex_column_normalized(z, n, ldz, 0, "cstedc compz V");
        assert_complex_column_normalized(z, n, ldz, 1, "cstedc compz V");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstedc compz V");
        ASSERT_EQ_FLT(__imag__ z[0], 0.0F, 1.0E-5F, "cstedc compz V imag 0");
        ASSERT_EQ_FLT(__imag__ z[1], 0.0F, 1.0E-5F, "cstedc compz V imag 1");
        ASSERT_EQ_FLT(__imag__ z[2], 0.0F, 1.0E-5F, "cstedc compz V imag 2");
        ASSERT_EQ_FLT(__imag__ z[3], 0.0F, 1.0E-5F, "cstedc compz V imag 3");
    }
}

int main(void) {
    srand(42);
    test_cstedc_basic();
    print_test_summary("cstedc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
