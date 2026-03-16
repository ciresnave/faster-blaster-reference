/* Test for cspsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *rcond, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info);

static void test_cspsvx_basic(void) {
    TEST_SUITE("cspsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float _Complex ap[1] = {0};
    float _Complex afp[1] = {0};
    int ipiv[1] = {0};
    float _Complex b[1] = {0};
    int ldb = 1;
    float _Complex x[1] = {0};
    int ldx = 1;
    float _Complex rcond[1] = {0};
    float _Complex ferr[1] = {0};
    float _Complex berr[1] = {0};
    float _Complex work[1] = {0};
    int iwork[1] = {0};
    int info = 0;

    cspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, &info);
    ASSERT_TRUE(info == 0, "cspsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cspsvx_basic();
    print_test_summary("cspsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
