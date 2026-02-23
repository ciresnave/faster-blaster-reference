/* Test for slaebz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaebz_(int *ijob, int *n, float *d, float *e, float *e2, int *m, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);

static void test_slaebz_basic(void) {
    TEST_SUITE("slaebz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int ijob = 0;
    int n = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    float e2[1] = {0.0f};
    int m = 0;
    float w[1] = {0.0f};
    int iblock = 0;
    int isplit = 0;
    float work[1] = {0.0f};
    int iwork = 0;
    int info = 0;
        slaebz_(&ijob, &n, d, e, e2, &m, w, &iblock, &isplit, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "slaebz_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaebz_basic();
    print_test_summary("slaebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
