/* Test for slagts_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slagts_(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol, int *info);

static void test_slagts_basic(void) {
    TEST_SUITE("slagts_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int job = 0;
    int n = 0;
    float a[1] = {0.0f};
    float b[1] = {0.0f};
    float c[1] = {0.0f};
    float d[1] = {0.0f};
    int in = 0;
    float y[1] = {0.0f};
    float tol[1] = {0.0f};
    int info = 0;
        slagts_(&job, &n, a, b, c, d, &in, y, tol, &info);
    ASSERT_TRUE(info == 0, "slagts_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slagts_basic();
    print_test_summary("slagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
