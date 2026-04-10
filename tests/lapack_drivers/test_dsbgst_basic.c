#include "../test_common.h"

extern void dsbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                    double *x, int *ldx, double *work, int *info);

static void test_dsbgst_basic(void) {
    TEST_SUITE("dsbgst_ basic");

    TEST_CASE("Invalid vect returns argument error");
    {
        char vect = 'X';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0, 2.0, 1.0, 8.0, 2.0, 18.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 3.0};
        int ldbb = 1;
        double x[9] = {0.0};
        int ldx = 3;
        double work[3] = {0.0};
        int info = 0;

        dsbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, -1, "dsbgst invalid vect");
    }

    TEST_CASE("Invalid ldx returns argument error when vect is V");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0, 2.0, 1.0, 8.0, 2.0, 18.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 3.0};
        int ldbb = 1;
        double x[1] = {0.0};
        int ldx = 1;
        double work[3] = {0.0};
        int info = 0;

        dsbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, -11, "dsbgst invalid ldx");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        char vect = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 0;
        int kb = 0;
        double ab[1] = {0.0};
        int ldab = 1;
        double bb[1] = {1.0};
        int ldbb = 1;
        double x[1] = {0.0};
        int ldx = 1;
        double work[1] = {0.0};
        int info = -1;

        dsbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, 0, "dsbgst quick return info");
    }

    TEST_CASE("Upper diagonal factor reduces tridiagonal band and returns X");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0, 2.0, 1.0, 8.0, 2.0, 18.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 3.0};
        int ldbb = 1;
        double x[9] = {0.0};
        int ldx = 3;
        double work[3] = {0.0};
        int info = -1;

        dsbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, 0, "dsbgst upper info");
        ASSERT_EQ_DBL(ab[1], 2.0, 1.0E-12, "dsbgst upper diag 0");
        ASSERT_EQ_DBL(ab[3], 2.0, 1.0E-12, "dsbgst upper diag 1");
        ASSERT_EQ_DBL(ab[5], 2.0, 1.0E-12, "dsbgst upper diag 2");
        ASSERT_EQ_DBL(ab[2], 0.5, 1.0E-12, "dsbgst upper offdiag 0");
        ASSERT_EQ_DBL(ab[4], 1.0 / 3.0, 1.0E-12, "dsbgst upper offdiag 1");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dsbgst x 00");
        ASSERT_EQ_DBL(x[4], 0.5, 1.0E-12, "dsbgst x 11");
        ASSERT_EQ_DBL(x[8], 1.0 / 3.0, 1.0E-12, "dsbgst x 22");
        ASSERT_EQ_DBL(x[1], 0.0, 1.0E-12, "dsbgst x 10");
        ASSERT_EQ_DBL(x[3], 0.0, 1.0E-12, "dsbgst x 01");
    }

    TEST_CASE("Lower diagonal factor reduces tridiagonal band");
    {
        char vect = 'N';
        char uplo = 'L';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {2.0, 1.0, 8.0, 2.0, 18.0, 0.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 3.0};
        int ldbb = 1;
        double x[1] = {0.0};
        int ldx = 1;
        double work[3] = {0.0};
        int info = -1;

        dsbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, 0, "dsbgst lower info");
        ASSERT_EQ_DBL(ab[0], 2.0, 1.0E-12, "dsbgst lower diag 0");
        ASSERT_EQ_DBL(ab[2], 2.0, 1.0E-12, "dsbgst lower diag 1");
        ASSERT_EQ_DBL(ab[4], 2.0, 1.0E-12, "dsbgst lower diag 2");
        ASSERT_EQ_DBL(ab[1], 0.5, 1.0E-12, "dsbgst lower offdiag 0");
        ASSERT_EQ_DBL(ab[3], 1.0 / 3.0, 1.0E-12, "dsbgst lower offdiag 1");
    }
}

int main(void) {
    srand(42);
    test_dsbgst_basic();
    print_test_summary("dsbgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
