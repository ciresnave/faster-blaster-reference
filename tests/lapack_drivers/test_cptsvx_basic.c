/* Test for cptsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cptsvx_(char *fact, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work, int *info);

static void test_cptsvx_basic(void) {
    TEST_SUITE("cptsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    int n = 0;
    int nrhs = 0;
    float d[1] = {0.0f};
    float _Complex e[1] = {0.0f};
    float df[1] = {0.0f};
    float _Complex ef[1] = {0.0f};
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex x[1] = {0.0f};
    int ldx = 1;
    float rcond[1] = {0.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    int info = 0;
        cptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, rcond, ferr, berr, work, &info);
    ASSERT_TRUE(info == 0, "cptsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cptsvx_basic();
    print_test_summary("cptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
