/* Test for slagtf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slagtf_(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in, int *info);

static void test_slagtf_basic(void) {
    TEST_SUITE("slagtf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float a[1] = {0.0f};
    float lambda[1] = {0.0f};
    float b[1] = {0.0f};
    float c[1] = {0.0f};
    float tol[1] = {0.0f};
    float d[1] = {0.0f};
    int in = 0;
    int info = 0;
        slagtf_(&n, a, lambda, b, c, tol, d, &in, &info);
    ASSERT_TRUE(info == 0, "slagtf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slagtf_basic();
    print_test_summary("slagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
