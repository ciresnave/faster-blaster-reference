/* Test for dptsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dptsvx_(char *fact, int *n, int *nrhs, double *d, double *e, double *df, double *ef, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *info);

static void test_dptsvx_basic(void) {
    TEST_SUITE("dptsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    int n = 0;
    int nrhs = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double df[1] = {0.0};
    double ef[1] = {0.0};
    double b[1] = {0.0};
    int ldb = 1;
    double x[1] = {0.0};
    int ldx = 1;
    double rcond[1] = {0.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int info = 0;
        dptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, rcond, ferr, berr, work, &info);
    ASSERT_TRUE(info == 0, "dptsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dptsvx_basic();
    print_test_summary("dptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
