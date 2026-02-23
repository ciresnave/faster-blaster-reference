/* Test for zptsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zptsvx_(char *fact, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr, double _Complex *work, int *info);

static void test_zptsvx_basic(void) {
    TEST_SUITE("zptsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    int n = 0;
    int nrhs = 0;
    double d[1] = {0.0};
    double _Complex e[1] = {0.0};
    double df[1] = {0.0};
    double _Complex ef[1] = {0.0};
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex x[1] = {0.0};
    int ldx = 1;
    double rcond[1] = {0.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double _Complex work[1] = {0.0};
    int info = 0;
        zptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, rcond, ferr, berr, work, &info);
    ASSERT_TRUE(info == 0, "zptsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zptsvx_basic();
    print_test_summary("zptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
