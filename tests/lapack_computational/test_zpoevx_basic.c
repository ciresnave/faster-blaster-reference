/* Deterministic tests for zpoevx_ compatibility alias. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static double complex_abs_sq_d(double _Complex value) {
    const double real_part = __real__ value;
    const double imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static void assert_column_normalized(const double _Complex *a, int n, int lda, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];
    int row;

    for (row = 0; row < n; row++) {
        norm_sq += complex_abs_sq_d(a[row + (column * lda)]);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 3.0E-10, message);
}

static void test_zpoevx_basic(void) {
    TEST_SUITE("zpoevx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'V';
        char range = 'X';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0, 0.0};
        double _Complex z[4] = {0};
        int ldz = 2;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[16] = {0.0};
        int iwork[16] = {0};
        int ifail[2] = {0};
        int info = 0;

        zpoevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "zpoevx_ rejects invalid range");
    }

    TEST_CASE("Workspace query returns recommended size");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0, 0.0, 0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[16] = {0.0};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        zpoevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zpoevx_ workspace query succeeds");
        ASSERT_TRUE((__real__ work[0]) >= 1.0, "zpoevx_ reports positive complex workspace");
    }

    TEST_CASE("Index range selects largest eigenpair");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 1.0), make_cd(2.0, 0.0)};
        int lda = 2;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 2;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0, 0.0};
        double _Complex z[4] = {0};
        int ldz = 2;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[16] = {0.0};
        int iwork[16] = {0};
        int ifail[2] = {0};
        int info = 0;

        zpoevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zpoevx_ computes selected eigenpair");
        ASSERT_EQ_INT(m, 1, "zpoevx_ returns one selected eigenvalue");
        ASSERT_EQ_DBL(w[0], 3.0, 3.0E-10, "zpoevx_ selects the largest eigenvalue");
        assert_column_normalized(z, n, ldz, 0, "zpoevx_");
    }
}

int main(void) {
    srand(42);
    test_zpoevx_basic();
    print_test_summary("zpoevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
