/* Test for clagtf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clagtf_(int *n, float _Complex *a, float _Complex *lambda, float _Complex *b, float _Complex *c, float _Complex *tol, float _Complex *d, int *in, int *info);

static void test_clagtf_basic(void) {
    TEST_SUITE("clagtf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float _Complex a[1] = {0.0f};
    float _Complex lambda[1] = {0.0f};
    float _Complex b[1] = {0.0f};
    float _Complex c[1] = {0.0f};
    float _Complex tol[1] = {0.0f};
    float _Complex d[1] = {0.0f};
    int in = 0;
    int info = 0;
        clagtf_(&n, a, lambda, b, c, tol, d, &in, &info);
    ASSERT_TRUE(info == 0, "clagtf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clagtf_basic();
    print_test_summary("clagtf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
