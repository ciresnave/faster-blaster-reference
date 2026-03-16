/* Test for dgesvx_ - expert LU driver with error bounds (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                    int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx,
                    double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dgesvx_input_validation(void) {
    TEST_SUITE("dgesvx_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldaf = 1, ldb = 1, ldx = 1, info = 0;
        const char fact = 'N', trans = 'N';
        char equed = 'N';
        double a[1] = {1.0}, af[1] = {1.0}, r[1] = {1.0}, c[1] = {1.0};
        double b[1] = {1.0}, x[1] = {0.0};
        double rcond, ferr[1], berr[1], work[4];
        int ipiv[1] = {0}, iwork[1] = {0};
        dgesvx_(&fact, &trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, r, c, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);
        ASSERT_TRUE(info < 0, "dgesvx_: n=-1 gives info < 0");
    }
}

static void test_dgesvx_solve(void) {
    TEST_SUITE("dgesvx_ 2x2 system solve");
    TEST_CASE("Solve [2 1; 1 3]*x = [5; 7] -> x = [1.6, 1.8] with fact='N'");
    {
        int n = 2, nrhs = 1, lda = 2, ldaf = 2, ldb = 2, ldx = 2, info = 0;
        const char fact = 'N', trans = 'N';
        char equed = 'N';
        double a[4] = {2.0, 1.0, 1.0, 3.0};
        double af[4] = {0.0, 0.0, 0.0, 0.0};
        double r[2] = {1.0, 1.0};
        double c[2] = {1.0, 1.0};
        double b[2] = {5.0, 7.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0, ferr[2], berr[2], work[8];
        int ipiv[2] = {0, 0}, iwork[2] = {0, 0};
        dgesvx_(&fact, &trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, r, c, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "dgesvx_: 2x2 solve returns info=0");
        ASSERT_EQ_DBL(x[0], 1.6, 1e-10, "dgesvx_: x[0] = 1.6");
        ASSERT_EQ_DBL(x[1], 1.8, 1e-10, "dgesvx_: x[1] = 1.8");
        ASSERT_TRUE(rcond > 0.0, "dgesvx_: rcond > 0 for nonsingular matrix");
    }
}

int main(void) {
    srand(42);
    test_dgesvx_input_validation();
    test_dgesvx_solve();
    print_test_summary("dgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
