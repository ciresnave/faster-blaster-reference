#include "../test_common.h"

extern void zhbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                    double _Complex *bb, int *ldbb, double _Complex *x, int *ldx, double _Complex *work, double *rwork,
                    int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhbgst_basic(void) {
    TEST_SUITE("zhbgst_ basic");

    TEST_CASE("Invalid vect returns argument error");
    {
        char vect = 'X';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {make_cd(1.0, 0.0), make_cd(2.0, 0.0), make_cd(3.0, 0.0)};
        int ldbb = 1;
        double _Complex x[9] = {0};
        int ldx = 3;
        double _Complex work[3] = {0};
        double rwork[3] = {0.0};
        int info = 0;

        zhbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, -1, "zhbgst invalid vect");
    }

    TEST_CASE("Invalid ldx returns argument error when vect is V");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0};
        int ldab = 2;
        double _Complex bb[3] = {make_cd(1.0, 0.0), make_cd(2.0, 0.0), make_cd(3.0, 0.0)};
        int ldbb = 1;
        double _Complex x[1] = {0};
        int ldx = 1;
        double _Complex work[3] = {0};
        double rwork[3] = {0.0};
        int info = 0;

        zhbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, -11, "zhbgst invalid ldx");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        char vect = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 0;
        int kb = 0;
        double _Complex ab[1] = {0};
        int ldab = 1;
        double _Complex bb[1] = {make_cd(1.0, 0.0)};
        int ldbb = 1;
        double _Complex x[1] = {0};
        int ldx = 1;
        double _Complex work[1] = {0};
        double rwork[1] = {0.0};
        int info = -1;

        zhbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zhbgst quick return info");
    }

    TEST_CASE("Upper diagonal factor reduces Hermitian tridiagonal band and returns X");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),  1.0 + (1.0 * _Complex_I),
                                 8.0 + (0.0 * _Complex_I), 2.0 + (-2.0 * _Complex_I), 18.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double _Complex bb[3] = {make_cd(1.0, 0.0), make_cd(2.0, 0.0), make_cd(3.0, 0.0)};
        int ldbb = 1;
        double _Complex x[9] = {0};
        int ldx = 3;
        double _Complex work[3] = {0};
        double rwork[3] = {0.0};
        int info = -1;

        zhbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zhbgst upper info");
        ASSERT_EQ_DBL(creal(ab[1]), 2.0, 1.0E-12, "zhbgst upper diag 0 real");
        ASSERT_EQ_DBL(cimag(ab[1]), 0.0, 1.0E-12, "zhbgst upper diag 0 imag");
        ASSERT_EQ_DBL(creal(ab[3]), 2.0, 1.0E-12, "zhbgst upper diag 1 real");
        ASSERT_EQ_DBL(cimag(ab[3]), 0.0, 1.0E-12, "zhbgst upper diag 1 imag");
        ASSERT_EQ_DBL(creal(ab[5]), 2.0, 1.0E-12, "zhbgst upper diag 2 real");
        ASSERT_EQ_DBL(cimag(ab[5]), 0.0, 1.0E-12, "zhbgst upper diag 2 imag");
        ASSERT_EQ_DBL(creal(ab[2]), 0.5, 1.0E-12, "zhbgst upper offdiag 0 real");
        ASSERT_EQ_DBL(cimag(ab[2]), 0.5, 1.0E-12, "zhbgst upper offdiag 0 imag");
        ASSERT_EQ_DBL(creal(ab[4]), 1.0 / 3.0, 1.0E-12, "zhbgst upper offdiag 1 real");
        ASSERT_EQ_DBL(cimag(ab[4]), -1.0 / 3.0, 1.0E-12, "zhbgst upper offdiag 1 imag");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zhbgst x 00 real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0E-12, "zhbgst x 00 imag");
        ASSERT_EQ_DBL(creal(x[4]), 0.5, 1.0E-12, "zhbgst x 11 real");
        ASSERT_EQ_DBL(cimag(x[4]), 0.0, 1.0E-12, "zhbgst x 11 imag");
        ASSERT_EQ_DBL(creal(x[8]), 1.0 / 3.0, 1.0E-12, "zhbgst x 22 real");
        ASSERT_EQ_DBL(cimag(x[8]), 0.0, 1.0E-12, "zhbgst x 22 imag");
    }

    TEST_CASE("Lower diagonal factor reduces Hermitian tridiagonal band");
    {
        char vect = 'N';
        char uplo = 'L';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {2.0 + (0.0 * _Complex_I), 1.0 + (-1.0 * _Complex_I), 8.0 + (0.0 * _Complex_I),
                                 2.0 + (2.0 * _Complex_I), 18.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double _Complex bb[3] = {make_cd(1.0, 0.0), make_cd(2.0, 0.0), make_cd(3.0, 0.0)};
        int ldbb = 1;
        double _Complex x[1] = {0};
        int ldx = 1;
        double _Complex work[3] = {0};
        double rwork[3] = {0.0};
        int info = -1;

        zhbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zhbgst lower info");
        ASSERT_EQ_DBL(creal(ab[0]), 2.0, 1.0E-12, "zhbgst lower diag 0 real");
        ASSERT_EQ_DBL(cimag(ab[0]), 0.0, 1.0E-12, "zhbgst lower diag 0 imag");
        ASSERT_EQ_DBL(creal(ab[2]), 2.0, 1.0E-12, "zhbgst lower diag 1 real");
        ASSERT_EQ_DBL(cimag(ab[2]), 0.0, 1.0E-12, "zhbgst lower diag 1 imag");
        ASSERT_EQ_DBL(creal(ab[4]), 2.0, 1.0E-12, "zhbgst lower diag 2 real");
        ASSERT_EQ_DBL(cimag(ab[4]), 0.0, 1.0E-12, "zhbgst lower diag 2 imag");
        ASSERT_EQ_DBL(creal(ab[1]), 0.5, 1.0E-12, "zhbgst lower offdiag 0 real");
        ASSERT_EQ_DBL(cimag(ab[1]), -0.5, 1.0E-12, "zhbgst lower offdiag 0 imag");
        ASSERT_EQ_DBL(creal(ab[3]), 1.0 / 3.0, 1.0E-12, "zhbgst lower offdiag 1 real");
        ASSERT_EQ_DBL(cimag(ab[3]), 1.0 / 3.0, 1.0E-12, "zhbgst lower offdiag 1 imag");
    }
}

int main(void) {
    srand(42);
    test_zhbgst_basic();
    print_test_summary("zhbgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
