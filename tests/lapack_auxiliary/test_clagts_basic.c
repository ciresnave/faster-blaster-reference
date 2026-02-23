/* Test for clagts_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clagts_(int *job, int *n, float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *d, int *in, float _Complex *y, float _Complex *tol, int *info);

static void test_clagts_basic(void) {
    TEST_SUITE("clagts_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int job = 0;
    int n = 0;
    float _Complex a[1] = {0.0f};
    float _Complex b[1] = {0.0f};
    float _Complex c[1] = {0.0f};
    float _Complex d[1] = {0.0f};
    int in = 0;
    float _Complex y[1] = {0.0f};
    float _Complex tol[1] = {0.0f};
    int info = 0;
        clagts_(&job, &n, a, b, c, d, &in, y, tol, &info);
    ASSERT_TRUE(info == 0, "clagts_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clagts_basic();
    print_test_summary("clagts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
