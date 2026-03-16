/* Test for sgtsvx_ - solve tridiagonal system with error bounds (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const float *dl, const float *d,
                    const float *du, float *dlf, float *df, float *duf, float *du2, int *ipiv, const float *B,
                    const int *ldb, float *X, const int *ldx, float *rcond, float *ferr, float *berr, float *work,
                    int *iwork, int *info);

static void test_sgtsvx_tridiagonal_solve(void) {
    TEST_SUITE("sgtsvx_ tridiagonal solve");
    TEST_CASE("Solve [2 -1; -1 2]*x = [1; 1] -> x = [1.0, 1.0]");
    {
        /* Matrix: sub=-1, diag=[2,2], super=-1: A=[2,-1;-1,2], solve Ax=[1;1], x=[1,1] */
        int n = 2, nrhs = 1, ldb = 2, ldx = 2, info = 0;
        const char fact = 'N', trans = 'N';
        float dl[1] = {-1.0f};
        float d[2] = {2.0f, 2.0f};
        float du[1] = {-1.0f};
        float dlf[1], df[2], duf[1], du2[1];
        int ipiv[2];
        float B[2] = {1.0f, 1.0f};
        float X[2] = {0.0f, 0.0f};
        float rcond, ferr[1], berr[1], work[8];
        int iwork[2];
        sgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, B, &ldb, X, &ldx, &rcond, ferr, berr,
                work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sgtsvx_: tridiagonal solve returns info=0");
        ASSERT_EQ_FLT(X[0], 1.0f, 1e-5f, "sgtsvx_: X[0] = 1.0");
        ASSERT_EQ_FLT(X[1], 1.0f, 1e-5f, "sgtsvx_: X[1] = 1.0");
        ASSERT_TRUE(rcond > 0.0f, "sgtsvx_: rcond > 0 for nonsingular tridiagonal");
    }
}

int main(void) {
    srand(42);
    test_sgtsvx_tridiagonal_solve();
    print_test_summary("sgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
