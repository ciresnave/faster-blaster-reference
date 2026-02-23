/* Test for slarra_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarra_(int *n, float *d, float *e, float *e2, int *spltpnt, float *rtol1, float *rtol2);

static void test_slarra_basic(void) {
    TEST_SUITE("slarra_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    float e2[1] = {0.0f};
    int spltpnt = 0;
    float rtol1[1] = {0.0f};
    float rtol2[1] = {0.0f};
        slarra_(&n, d, e, e2, &spltpnt, rtol1, rtol2);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slarra_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarra_basic();
    print_test_summary("slarra_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
