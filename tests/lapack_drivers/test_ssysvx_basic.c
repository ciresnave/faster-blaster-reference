/* Test for ssysvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);

static void test_ssysvx_basic(void) {
    TEST_SUITE("ssysvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float af[1] = {0.0f};
    int ldaf = 0;
    int ipiv = 0;
    float b[1] = {0.0f};
    int ldb = 1;
    float x[1] = {0.0f};
    int ldx = 1;
    float rcond[1] = {0.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int info = 0;
        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &ipiv, b, &ldb, x, &ldx, rcond, ferr, berr, work, &lwork, &iwork, &info);
    ASSERT_TRUE(info == 0, "ssysvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssysvx_basic();
    print_test_summary("ssysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
