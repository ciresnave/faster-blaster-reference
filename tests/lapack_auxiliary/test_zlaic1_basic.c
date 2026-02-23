/* Test for zlaic1_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlaic1_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);

static void test_zlaic1_basic(void) {
    TEST_SUITE("zlaic1_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex x[1] = {0.0};
    double _Complex y[1] = {0.0};
    double _Complex z[1] = {0.0};
    int info = 0;
        zlaic1_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "zlaic1_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaic1_basic();
    print_test_summary("zlaic1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
