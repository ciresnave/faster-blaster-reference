/* Additional dedicated tests for cstegr_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <stdio.h>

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

static void test_cstegr_basic_v2(void) {
    TEST_SUITE("cstegr_ basic v2");

    TEST_CASE("Detects empty value subset beyond the spectrum");
    {
        char jobz = 'N';
        char range = 'V';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 5.25F;
        float vu = 6.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = -1;
        float w[3] = {0.0F, 0.0F, 0.0F};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstegr empty value subset info");
        ASSERT_EQ_INT(m, 0, "cstegr empty value subset count");
    }

    TEST_CASE("Non-unit padded layout returns index subset eigenvectors");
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
        float w[3] = {0.0F, 0.0F, 0.0F};
        float _Complex z[10];
        const float _Complex pad = __builtin_complex(-77.0F, 13.0F);
        int ldz = 5;
        int isuppz[4] = {0, 0, 0, 0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "cstegr non-unit subset info");
        ASSERT_EQ_INT(m, 2, "cstegr non-unit subset count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-4F, "cstegr non-unit subset eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 1.0E-4F, "cstegr non-unit subset eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "cstegr non-unit subset support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "cstegr non-unit subset support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "cstegr non-unit subset support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "cstegr non-unit subset support 1 end");
        assert_complex_column_normalized(z, n, ldz, 0, "cstegr non-unit subset");
        assert_complex_column_normalized(z, n, ldz, 1, "cstegr non-unit subset");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "cstegr non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "cstegr non-unit subset");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "cstegr non-unit subset");
    }
}

int main(void) {
    srand(42);
    test_cstegr_basic_v2();
    print_test_summary("cstegr_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
