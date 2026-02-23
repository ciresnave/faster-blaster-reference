/* Test for claexc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void claexc_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info);

static void test_claexc_basic(void) {
    TEST_SUITE("claexc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float _Complex x[1] = {0.0f};
    float _Complex y[1] = {0.0f};
    float _Complex z[1] = {0.0f};
    int info = 0;
        claexc_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "claexc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_claexc_basic();
    print_test_summary("claexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
