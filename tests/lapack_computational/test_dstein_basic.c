/* Test for dstein_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dstein_(const int *n, const double *d, const double *e, const int *m, double *w, const int *iblock, const int *isplit, double *z, const int *ldz, double *work, int *iwork, int *ifail, int *info);

static void test_dstein_basic(void) {
    TEST_SUITE("dstein_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    int m = 0;
    double w[1] = {0.0};
    int iblock = 0;
    int isplit = 0;
    double z[1] = {0.0};
    int ldz = 1;
    double work[1] = {0.0};
    int iwork = 0;
    int ifail = 0;
    int info = 0;
        dstein_(&n, d, e, &m, w, &iblock, &isplit, z, &ldz, work, &iwork, &ifail, &info);
    ASSERT_TRUE(info == 0, "dstein_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dstein_basic();
    print_test_summary("dstein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
