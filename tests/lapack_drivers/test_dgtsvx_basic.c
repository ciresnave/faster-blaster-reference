/* Deterministic tests for dgtsvx_. */
#include "../test_common.h"

extern void dgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const double *dl,
                    const double *d, const double *du, double *dlf, double *df, double *duf, double *du2, int *ipiv,
                    const double *b, const int *ldb, double *x, const int *ldx, double *rcond, double *ferr,
                    double *berr, double *work, int *iwork, int *info);

static void test_dgtsvx_basic(void) {
    TEST_SUITE("dgtsvx_ basic");

    TEST_CASE("Solves a 1x1 real tridiagonal system with error estimates");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double dl[1] = {0.0};
        double d[1] = {4.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {0.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        int ipiv[1] = {0};
        double b[1] = {8.0};
        double x[1] = {0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[3] = {0.0, 0.0, 0.0};
        int iwork[1] = {0};

        dgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgtsvx_ returns success");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "dgtsvx_ computes the solution");
        ASSERT_TRUE(rcond > 0.0, "dgtsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "dgtsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0, "dgtsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "dgtsvx_ reports a nonnegative backward error estimate");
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
        double dl[1] = {0.0};
        double d[1] = {0.0};
        double du[1] = {0.0};
        double dlf[1] = {0.0};
        double df[1] = {0.0};
        double duf[1] = {0.0};
        double du2[1] = {0.0};
        int ipiv[1] = {0};
        double b[1] = {8.0};
        double x[1] = {123.0};
        double rcond = 456.0;
        double ferr[1] = {789.0};
        double berr[1] = {321.0};
        double work[3] = {0.0, 0.0, 0.0};
        int iwork[1] = {0};

        dgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgtsvx_ quick-return succeeds");
        ASSERT_EQ_DBL(x[0], 123.0, 0.0, "dgtsvx_ leaves X unchanged on quick return");
        ASSERT_EQ_DBL(rcond, 456.0, 0.0, "dgtsvx_ leaves RCOND unchanged on quick return");
        ASSERT_EQ_DBL(ferr[0], 789.0, 0.0, "dgtsvx_ leaves FERR unchanged on quick return");
        ASSERT_EQ_DBL(berr[0], 321.0, 0.0, "dgtsvx_ leaves BERR unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_dgtsvx_basic();
    print_test_summary("dgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
