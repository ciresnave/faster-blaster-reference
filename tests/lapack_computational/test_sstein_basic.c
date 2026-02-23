/* Test for sstein_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sstein_(const int *n, const float *d, const float *e, const int *m, float *w, const int *iblock, const int *isplit, float *z, const int *ldz, float *work, int *iwork, int *ifail, int *info);

static void test_sstein_basic(void) {
    TEST_SUITE("sstein_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    int m = 0;
    float w[1] = {0.0f};
    int iblock = 0;
    int isplit = 0;
    float z[1] = {0.0f};
    int ldz = 1;
    float work[1] = {0.0f};
    int iwork = 0;
    int ifail = 0;
    int info = 0;
        sstein_(&n, d, e, &m, w, &iblock, &isplit, z, &ldz, work, &iwork, &ifail, &info);
    ASSERT_TRUE(info == 0, "sstein_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sstein_basic();
    print_test_summary("sstein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
