/* Test for dlarrc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarrc_(char *jobt, int *n, double *vl, double *vu, double *d, double *e, double *pivmin, int *isplit, int *m, int *tlmax, double *lam, int *iwork, int *info);

static void test_dlarrc_basic(void) {
    TEST_SUITE("dlarrc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobt = 'N';
    int n = 0;
    double vl[1] = {0.0};
    double vu[1] = {0.0};
    double d[1] = {0.0};
    double e[1] = {0.0};
    double pivmin[1] = {0.0};
    int isplit = 0;
    int m = 0;
    int tlmax = 0;
    double lam[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dlarrc_(&jobt, &n, vl, vu, d, e, pivmin, &isplit, &m, &tlmax, lam, &iwork, &info);
    ASSERT_TRUE(info == 0, "dlarrc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarrc_basic();
    print_test_summary("dlarrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
