/* Tests for zstedc_ */
#include "../test_common.h"

#include <stdio.h>

extern void zstedc_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double _Complex *work,
                    int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

static void assert_complex_column_normalized(const double _Complex *z, int n, int ldz, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        const double real = __real__ z[row + (column * ldz)];
        const double imag = __imag__ z[row + (column * ldz)];
        norm_sq += (real * real) + (imag * imag);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 1.0E-12, message);
}

static void assert_complex_columns_orthogonal(const double _Complex *z, int n, int ldz, int left_col, int right_col,
                                              const char *label) {
    double dot_real = 0.0;
    double dot_imag = 0.0;
    char message_real[128];
    char message_imag[128];

    for (int row = 0; row < n; row++) {
        const double left_real = __real__ z[row + (left_col * ldz)];
        const double left_imag = __imag__ z[row + (left_col * ldz)];
        const double right_real = __real__ z[row + (right_col * ldz)];
        const double right_imag = __imag__ z[row + (right_col * ldz)];

        dot_real += (left_real * right_real) + (left_imag * right_imag);
        dot_imag += (left_real * right_imag) - (left_imag * right_real);
    }

    snprintf(message_real, sizeof(message_real), "%s columns %d and %d orthogonal real", label, left_col, right_col);
    snprintf(message_imag, sizeof(message_imag), "%s columns %d and %d orthogonal imag", label, left_col, right_col);
    ASSERT_EQ_DBL(dot_real, 0.0, 1.0E-12, message_real);
    ASSERT_EQ_DBL(dot_imag, 0.0, 1.0E-12, message_imag);
}

static void assert_complex_tridiagonal_residual(const double *d, const double *e, int n, const double _Complex *z,
                                                int ldz, int column, double eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        double accum_real = d[row] * (__real__ z[row + (column * ldz)]);
        double accum_imag = d[row] * (__imag__ z[row + (column * ldz)]);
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
        ASSERT_EQ_DBL(accum_real, eigenvalue * (__real__ z[row + (column * ldz)]), 1.0E-12, message_real);
        ASSERT_EQ_DBL(accum_imag, eigenvalue * (__imag__ z[row + (column * ldz)]), 1.0E-12, message_imag);
    }
}

static void test_zstedc_basic(void) {
    TEST_SUITE("zstedc_ basic");

    TEST_CASE("Invalid compz returns argument error");
    {
        char compz = 'X';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double _Complex work[4] = {0.0};
        int lwork = 4;
        double rwork[40] = {0.0};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "zstedc rejects invalid compz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char compz = 'N';
        int n = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex z[1] = {0.0};
        int ldz = 1;
        double _Complex work[1] = {0.0};
        int lwork = 1;
        double rwork[1] = {0.0};
        int lrwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "zstedc rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char compz = 'I';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[2] = {0.0};
        int ldz = 1;
        double _Complex work[4] = {0.0};
        int lwork = 4;
        double rwork[40] = {0.0};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -6, "zstedc validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char compz = 'I';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double _Complex z[9] = {0.0};
        int ldz = 3;
        double _Complex work[1] = {0.0};
        int lwork = -1;
        double rwork[1] = {0.0};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstedc workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 9.0, 1.0E-12, "zstedc workspace query lwork");
        ASSERT_EQ_DBL(rwork[0], 81.0, 1.0E-12, "zstedc workspace query lrwork");
        ASSERT_EQ_INT(iwork[0], 24, "zstedc workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char compz = 'N';
        int n = 0;
        double d[1] = {123.0};
        double e[1] = {456.0};
        double _Complex z[1] = {0.0};
        int ldz = 1;
        double _Complex work[1] = {0.0};
        int lwork = 1;
        double rwork[1] = {0.0};
        int lrwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -9;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstedc n=0 info");
    }

    TEST_CASE("Compz I returns real orthonormal eigenbasis in complex storage");
    {
        char compz = 'I';
        int n = 2;
        const double diag[2] = {2.0, 2.0};
        const double offdiag[1] = {1.0};
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double _Complex work[4] = {0.0};
        int lwork = 4;
        double rwork[40] = {0.0};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstedc compz I info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "zstedc compz I eigenvalue 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zstedc compz I eigenvalue 1");
        assert_complex_column_normalized(z, n, ldz, 0, "zstedc compz I");
        assert_complex_column_normalized(z, n, ldz, 1, "zstedc compz I");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstedc compz I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "zstedc compz I");
        assert_complex_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "zstedc compz I");
        ASSERT_EQ_DBL(__imag__ z[0], 0.0, 1.0E-12, "zstedc compz I imag 0");
        ASSERT_EQ_DBL(__imag__ z[3], 0.0, 1.0E-12, "zstedc compz I imag 3");
    }

    TEST_CASE("Compz V multiplies existing complex basis by real eigenvectors");
    {
        char compz = 'V';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {1.0, 0.0, 0.0, 1.0};
        int ldz = 2;
        double _Complex work[4] = {0.0};
        int lwork = 4;
        double rwork[40] = {0.0};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zstedc compz V info");
        assert_complex_column_normalized(z, n, ldz, 0, "zstedc compz V");
        assert_complex_column_normalized(z, n, ldz, 1, "zstedc compz V");
        assert_complex_columns_orthogonal(z, n, ldz, 0, 1, "zstedc compz V");
        ASSERT_EQ_DBL(__imag__ z[0], 0.0, 1.0E-12, "zstedc compz V imag 0");
        ASSERT_EQ_DBL(__imag__ z[1], 0.0, 1.0E-12, "zstedc compz V imag 1");
        ASSERT_EQ_DBL(__imag__ z[2], 0.0, 1.0E-12, "zstedc compz V imag 2");
        ASSERT_EQ_DBL(__imag__ z[3], 0.0, 1.0E-12, "zstedc compz V imag 3");
    }
}

int main(void) {
    srand(42);
    test_zstedc_basic();
    print_test_summary("zstedc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
