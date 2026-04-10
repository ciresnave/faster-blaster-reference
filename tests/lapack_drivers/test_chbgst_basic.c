#include "../test_common.h"

extern void chbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
                    int *ldbb, float _Complex *x, int *ldx, float _Complex *work, float *rwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chbgst_basic(void) {
    TEST_SUITE("chbgst_ basic");

    TEST_CASE("Invalid vect returns argument error");
    {
        char vect = 'X';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldbb = 1;
        float _Complex x[9] = {0};
        int ldx = 3;
        float _Complex work[3] = {0};
        float rwork[3] = {0.0F};
        int info = 0;

        chbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, -1, "chbgst invalid vect");
    }

    TEST_CASE("Invalid ldx returns argument error when vect is V");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0};
        int ldab = 2;
        float _Complex bb[3] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldbb = 1;
        float _Complex x[1] = {0};
        int ldx = 1;
        float _Complex work[3] = {0};
        float rwork[3] = {0.0F};
        int info = 0;

        chbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, -11, "chbgst invalid ldx");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        char vect = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 0;
        int kb = 0;
        float _Complex ab[1] = {0};
        int ldab = 1;
        float _Complex bb[1] = {make_cf(1.0F, 0.0F)};
        int ldbb = 1;
        float _Complex x[1] = {0};
        int ldx = 1;
        float _Complex work[1] = {0};
        float rwork[1] = {0.0F};
        int info = -1;

        chbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "chbgst quick return info");
    }

    TEST_CASE("Upper diagonal factor reduces Hermitian tridiagonal band and returns X");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),  1.0F + (1.0F * _Complex_I),
                                8.0F + (0.0F * _Complex_I), 2.0F + (-2.0F * _Complex_I), 18.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float _Complex bb[3] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldbb = 1;
        float _Complex x[9] = {0};
        int ldx = 3;
        float _Complex work[3] = {0};
        float rwork[3] = {0.0F};
        int info = -1;

        chbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "chbgst upper info");
        ASSERT_EQ_FLT(crealf(ab[1]), 2.0F, 1.0E-6F, "chbgst upper diag 0 real");
        ASSERT_EQ_FLT(cimagf(ab[1]), 0.0F, 1.0E-6F, "chbgst upper diag 0 imag");
        ASSERT_EQ_FLT(crealf(ab[3]), 2.0F, 1.0E-6F, "chbgst upper diag 1 real");
        ASSERT_EQ_FLT(cimagf(ab[3]), 0.0F, 1.0E-6F, "chbgst upper diag 1 imag");
        ASSERT_EQ_FLT(crealf(ab[5]), 2.0F, 1.0E-6F, "chbgst upper diag 2 real");
        ASSERT_EQ_FLT(cimagf(ab[5]), 0.0F, 1.0E-6F, "chbgst upper diag 2 imag");
        ASSERT_EQ_FLT(crealf(ab[2]), 0.5F, 1.0E-6F, "chbgst upper offdiag 0 real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 0.5F, 1.0E-6F, "chbgst upper offdiag 0 imag");
        ASSERT_EQ_FLT(crealf(ab[4]), 1.0F / 3.0F, 1.0E-6F, "chbgst upper offdiag 1 real");
        ASSERT_EQ_FLT(cimagf(ab[4]), -1.0F / 3.0F, 1.0E-6F, "chbgst upper offdiag 1 imag");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "chbgst x 00 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0E-6F, "chbgst x 00 imag");
        ASSERT_EQ_FLT(crealf(x[4]), 0.5F, 1.0E-6F, "chbgst x 11 real");
        ASSERT_EQ_FLT(cimagf(x[4]), 0.0F, 1.0E-6F, "chbgst x 11 imag");
        ASSERT_EQ_FLT(crealf(x[8]), 1.0F / 3.0F, 1.0E-6F, "chbgst x 22 real");
        ASSERT_EQ_FLT(cimagf(x[8]), 0.0F, 1.0E-6F, "chbgst x 22 imag");
    }

    TEST_CASE("Lower diagonal factor reduces Hermitian tridiagonal band");
    {
        char vect = 'N';
        char uplo = 'L';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {2.0F + (0.0F * _Complex_I), 1.0F + (-1.0F * _Complex_I), 8.0F + (0.0F * _Complex_I),
                                2.0F + (2.0F * _Complex_I), 18.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float _Complex bb[3] = {make_cf(1.0F, 0.0F), make_cf(2.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldbb = 1;
        float _Complex x[1] = {0};
        int ldx = 1;
        float _Complex work[3] = {0};
        float rwork[3] = {0.0F};
        int info = -1;

        chbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(info, 0, "chbgst lower info");
        ASSERT_EQ_FLT(crealf(ab[0]), 2.0F, 1.0E-6F, "chbgst lower diag 0 real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 0.0F, 1.0E-6F, "chbgst lower diag 0 imag");
        ASSERT_EQ_FLT(crealf(ab[2]), 2.0F, 1.0E-6F, "chbgst lower diag 1 real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 0.0F, 1.0E-6F, "chbgst lower diag 1 imag");
        ASSERT_EQ_FLT(crealf(ab[4]), 2.0F, 1.0E-6F, "chbgst lower diag 2 real");
        ASSERT_EQ_FLT(cimagf(ab[4]), 0.0F, 1.0E-6F, "chbgst lower diag 2 imag");
        ASSERT_EQ_FLT(crealf(ab[1]), 0.5F, 1.0E-6F, "chbgst lower offdiag 0 real");
        ASSERT_EQ_FLT(cimagf(ab[1]), -0.5F, 1.0E-6F, "chbgst lower offdiag 0 imag");
        ASSERT_EQ_FLT(crealf(ab[3]), 1.0F / 3.0F, 1.0E-6F, "chbgst lower offdiag 1 real");
        ASSERT_EQ_FLT(cimagf(ab[3]), 1.0F / 3.0F, 1.0E-6F, "chbgst lower offdiag 1 imag");
    }
}

int main(void) {
    srand(42);
    test_chbgst_basic();
    print_test_summary("chbgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
