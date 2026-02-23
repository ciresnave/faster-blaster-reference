/* Test for sptsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sptsvx_(char *fact, int *n, int *nrhs, float *d, float *e, float *df, float *ef, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *info);

static void test_sptsvx_basic(void) {
    TEST_SUITE("sptsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    int n = 0;
    int nrhs = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    float df[1] = {0.0f};
    float ef[1] = {0.0f};
    float b[1] = {0.0f};
    int ldb = 1;
    float x[1] = {0.0f};
    int ldx = 1;
    float rcond[1] = {0.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int info = 0;
        sptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, rcond, ferr, berr, work, &info);
    ASSERT_TRUE(info == 0, "sptsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sptsvx_basic();
    print_test_summary("sptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
