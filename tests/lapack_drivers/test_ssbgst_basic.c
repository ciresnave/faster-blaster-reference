#include "../test_common.h"

extern void ssbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                    float *x, int *ldx, float *work, int *info);

static void test_ssbgst_basic(void) {
    TEST_SUITE("ssbgst_ basic");

    TEST_CASE("Invalid vect returns argument error");
    {
        char vect = 'X';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, 1.0F, 8.0F, 2.0F, 18.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 3.0F};
        int ldbb = 1;
        float x[9] = {0.0F};
        int ldx = 3;
        float work[3] = {0.0F};
        int info = 0;

        ssbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, -1, "ssbgst invalid vect");
    }

    TEST_CASE("Invalid ldx returns argument error when vect is V");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, 1.0F, 8.0F, 2.0F, 18.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 3.0F};
        int ldbb = 1;
        float x[1] = {0.0F};
        int ldx = 1;
        float work[3] = {0.0F};
        int info = 0;

        ssbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, -11, "ssbgst invalid ldx");
    }

    TEST_CASE("Quick return succeeds for n equals zero");
    {
        char vect = 'N';
        char uplo = 'U';
        int n = 0;
        int ka = 0;
        int kb = 0;
        float ab[1] = {0.0F};
        int ldab = 1;
        float bb[1] = {1.0F};
        int ldbb = 1;
        float x[1] = {0.0F};
        int ldx = 1;
        float work[1] = {0.0F};
        int info = -1;

        ssbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, 0, "ssbgst quick return info");
    }

    TEST_CASE("Upper diagonal factor reduces tridiagonal band and returns X");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, 1.0F, 8.0F, 2.0F, 18.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 3.0F};
        int ldbb = 1;
        float x[9] = {0.0F};
        int ldx = 3;
        float work[3] = {0.0F};
        int info = -1;

        ssbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, 0, "ssbgst upper info");
        ASSERT_EQ_FLT(ab[1], 2.0F, 1.0E-6F, "ssbgst upper diag 0");
        ASSERT_EQ_FLT(ab[3], 2.0F, 1.0E-6F, "ssbgst upper diag 1");
        ASSERT_EQ_FLT(ab[5], 2.0F, 1.0E-6F, "ssbgst upper diag 2");
        ASSERT_EQ_FLT(ab[2], 0.5F, 1.0E-6F, "ssbgst upper offdiag 0");
        ASSERT_EQ_FLT(ab[4], 1.0F / 3.0F, 1.0E-6F, "ssbgst upper offdiag 1");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "ssbgst x 00");
        ASSERT_EQ_FLT(x[4], 0.5F, 1.0E-6F, "ssbgst x 11");
        ASSERT_EQ_FLT(x[8], 1.0F / 3.0F, 1.0E-6F, "ssbgst x 22");
        ASSERT_EQ_FLT(x[1], 0.0F, 1.0E-6F, "ssbgst x 10");
        ASSERT_EQ_FLT(x[3], 0.0F, 1.0E-6F, "ssbgst x 01");
    }

    TEST_CASE("Lower diagonal factor reduces tridiagonal band");
    {
        char vect = 'N';
        char uplo = 'L';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {2.0F, 1.0F, 8.0F, 2.0F, 18.0F, 0.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 3.0F};
        int ldbb = 1;
        float x[1] = {0.0F};
        int ldx = 1;
        float work[3] = {0.0F};
        int info = -1;

        ssbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(info, 0, "ssbgst lower info");
        ASSERT_EQ_FLT(ab[0], 2.0F, 1.0E-6F, "ssbgst lower diag 0");
        ASSERT_EQ_FLT(ab[2], 2.0F, 1.0E-6F, "ssbgst lower diag 1");
        ASSERT_EQ_FLT(ab[4], 2.0F, 1.0E-6F, "ssbgst lower diag 2");
        ASSERT_EQ_FLT(ab[1], 0.5F, 1.0E-6F, "ssbgst lower offdiag 0");
        ASSERT_EQ_FLT(ab[3], 1.0F / 3.0F, 1.0E-6F, "ssbgst lower offdiag 1");
    }
}

int main(void) {
    srand(42);
    test_ssbgst_basic();
    print_test_summary("ssbgst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
