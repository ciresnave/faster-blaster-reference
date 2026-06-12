/* Deterministic tests for cpoevx_ compatibility alias. */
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

static void test_cpoevx_basic(void) {
    TEST_SUITE("cpoevx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'V';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F)};
        int lda = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F, 0.0F};
        float _Complex z[4] = {0};
        int ldz = 2;
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[16] = {0.0F};
        int iwork[16] = {0};
        int ifail[2] = {0};
        int info = 0;

        cpoevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "cpoevx_ rejects invalid range");
    }

    TEST_CASE("Workspace query returns recommended size");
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
        float w[3] = {0.0F, 0.0F, 0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[1] = {0};
        int lwork = -1;
        float rwork[16] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        cpoevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "cpoevx_ workspace query succeeds");
        ASSERT_TRUE((__real__ work[0]) >= 1.0F, "cpoevx_ reports positive complex workspace");
    }

    TEST_CASE("Index range selects largest eigenpair");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, -1.0F), make_cf(0.0F, 1.0F), make_cf(2.0F, 0.0F)};
        int lda = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 2;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F, 0.0F};
        float _Complex z[4] = {0};
        int ldz = 2;
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[16] = {0.0F};
        int iwork[16] = {0};
        int ifail[2] = {0};
        int info = 0;

        cpoevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "cpoevx_ computes selected eigenpair");
        ASSERT_EQ_INT(m, 1, "cpoevx_ returns one selected eigenvalue");
        ASSERT_EQ_FLT(w[0], 3.0F, 3.0E-4F, "cpoevx_ selects the largest eigenvalue");
        assert_column_normalized(z, n, ldz, 0, "cpoevx_");
    }
}

int main(void) {
    srand(42);
    test_cpoevx_basic();
    print_test_summary("cpoevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
