/* Test for dlaebz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaebz_(int *ijob, int *n, double *d, double *e, double *e2, int *m, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);

static void test_dlaebz_basic(void) {
    TEST_SUITE("dlaebz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int ijob = 0;
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double e2[1] = {0.0};
    int m = 0;
    double w[1] = {0.0};
    int iblock = 0;
    int isplit = 0;
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dlaebz_(&ijob, &n, d, e, e2, &m, w, &iblock, &isplit, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "dlaebz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaebz_basic();
    print_test_summary("dlaebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
