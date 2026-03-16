/* Test for dgtsvx_ - solve tridiagonal system with error bounds (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const double *dl,
                    const double *d, const double *du, double *dlf, double *df, double *duf, double *du2, int *ipiv,
                    const double *b, const int *ldb, double *x, const int *ldx, double *rcond, double *ferr,
                    double *berr, double *work, int *iwork, int *info);

static void test_dgtsvx_tridiagonal_solve(void) {
    TEST_SUITE("dgtsvx_ tridiagonal solve");
    TEST_CASE("Solve [2 -1; -1 2]*x = [1; 1] -> x = [1.0, 1.0]");
    {
        int n = 2, nrhs = 1, ldb = 2, ldx = 2, info = 0;
        const char fact = 'N', trans = 'N';
        double dl[1] = {-1.0};
        double d[2] = {2.0, 2.0};
        double du[1] = {-1.0};
        double dlf[1], df[2], duf[1], du2[1];
        int ipiv[2];
        double b[2] = {1.0, 1.0};
        double x[2] = {0.0, 0.0};
        double rcond, ferr[1], berr[1], work[8];
        int iwork[2];
        dgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "dgtsvx_: tridiagonal solve returns info=0");
        ASSERT_EQ_DBL(x[0], 1.0, 1e-12, "dgtsvx_: x[0] = 1.0");
        ASSERT_EQ_DBL(x[1], 1.0, 1e-12, "dgtsvx_: x[1] = 1.0");
        ASSERT_TRUE(rcond > 0.0, "dgtsvx_: rcond > 0 for nonsingular tridiagonal");
    }
}

int main(void) {
    srand(42);
    test_dgtsvx_tridiagonal_solve();
    print_test_summary("dgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
