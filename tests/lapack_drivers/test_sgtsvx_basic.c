
/* Deterministic tests for sgtsvx_. */
#include "../test_common.h"

extern void sgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const float *dl, const float *d,
                    const float *du, float *dlf, float *df, float *duf, float *du2, int *ipiv, const float *b,
                    const int *ldb, float *x, const int *ldx, float *rcond, float *ferr, float *berr, float *work,
                    int *iwork, int *info);

static void test_sgtsvx_basic(void) {
    TEST_SUITE("sgtsvx_ basic");

    TEST_CASE("Solves a 1x1 real tridiagonal system with error estimates");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float dl[1] = {0.0F};
        float d[1] = {4.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {0.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        int ipiv[1] = {0};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[1] = {0};

        sgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgtsvx_ returns success");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-5F, "sgtsvx_ computes the solution");
        ASSERT_TRUE(rcond > 0.0F, "sgtsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "sgtsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0F, "sgtsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "sgtsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Quick-returns when there are no equations");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float dl[1] = {0.0F};
        float d[1] = {0.0F};
        float du[1] = {0.0F};
        float dlf[1] = {0.0F};
        float df[1] = {0.0F};
        float duf[1] = {0.0F};
        float du2[1] = {0.0F};
        int ipiv[1] = {0};
        float b[1] = {8.0F};
        float x[1] = {123.0F};
        float rcond = 456.0F;
        float ferr[1] = {789.0F};
        float berr[1] = {321.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[1] = {0};

        sgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgtsvx_ quick-return succeeds");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "sgtsvx_ leaves X unchanged on quick return");
        ASSERT_EQ_FLT(rcond, 456.0F, 0.0F, "sgtsvx_ leaves RCOND unchanged on quick return");
        ASSERT_EQ_FLT(ferr[0], 789.0F, 0.0F, "sgtsvx_ leaves FERR unchanged on quick return");
        ASSERT_EQ_FLT(berr[0], 321.0F, 0.0F, "sgtsvx_ leaves BERR unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_sgtsvx_basic();
    print_test_summary("sgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
