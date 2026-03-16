/* Test for sgesvx_ - expert LU driver with error bounds (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
                    int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond,
                    float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sgesvx_input_validation(void) {
    TEST_SUITE("sgesvx_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldaf = 1, ldb = 1, ldx = 1, info = 0;
        const char fact = 'N', trans = 'N';
        char equed = 'N';
        float a[1] = {1.0f}, af[1] = {1.0f}, r[1] = {1.0f}, c[1] = {1.0f};
        float b[1] = {1.0f}, x[1] = {0.0f};
        float rcond, ferr[1], berr[1], work[4];
        int ipiv[1] = {0}, iwork[1] = {0};
        sgesvx_(&fact, &trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, r, c, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);
        ASSERT_TRUE(info < 0, "sgesvx_: n=-1 gives info < 0");
    }
}

static void test_sgesvx_solve(void) {
    TEST_SUITE("sgesvx_ 2x2 system solve");
    TEST_CASE("Solve [2 1; 1 3]*x = [5; 7] -> x = [1.6, 1.8] with fact='N'");
    {
        int n = 2, nrhs = 1, lda = 2, ldaf = 2, ldb = 2, ldx = 2, info = 0;
        const char fact = 'N', trans = 'N';
        char equed = 'N';
        float a[4] = {2.0f, 1.0f, 1.0f, 3.0f};
        float af[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float r[2] = {1.0f, 1.0f};
        float c[2] = {1.0f, 1.0f};
        float b[2] = {5.0f, 7.0f};
        float x[2] = {0.0f, 0.0f};
        float rcond = 0.0f, ferr[2], berr[2], work[8];
        int ipiv[2] = {0, 0}, iwork[2] = {0, 0};
        sgesvx_(&fact, &trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, r, c, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sgesvx_: 2x2 solve returns info=0");
        ASSERT_EQ_FLT(x[0], 1.6f, 1e-4f, "sgesvx_: x[0] = 1.6");
        ASSERT_EQ_FLT(x[1], 1.8f, 1e-4f, "sgesvx_: x[1] = 1.8");
        ASSERT_TRUE(rcond > 0.0f, "sgesvx_: rcond > 0 for nonsingular matrix");
    }
}

int main(void) {
    srand(42);
    test_sgesvx_input_validation();
    test_sgesvx_solve();
    print_test_summary("sgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
