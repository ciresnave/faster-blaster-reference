/* Test for slarrc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarrc_(char *jobt, int *n, float *vl, float *vu, float *d, float *e, float *pivmin, int *isplit, int *m, int *tlmax, float *lam, int *iwork, int *info);

static void test_slarrc_basic(void) {
    TEST_SUITE("slarrc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char jobt = 'N';
    int n = 0;
    float vl[1] = {0.0f};
    float vu[1] = {0.0f};
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    float pivmin[1] = {0.0f};
    int isplit = 0;
    int m = 0;
    int tlmax = 0;
    float lam[1] = {0.0f};
    int iwork = 0;
    int info = 0;
        slarrc_(&jobt, &n, vl, vu, d, e, pivmin, &isplit, &m, &tlmax, lam, &iwork, &info);
    ASSERT_TRUE(info == 0, "slarrc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarrc_basic();
    print_test_summary("slarrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
