/* Test for zlags2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlags2_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);

static void test_zlags2_basic(void) {
    TEST_SUITE("zlags2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex x[1] = {0.0};
    double _Complex y[1] = {0.0};
    double _Complex z[1] = {0.0};
    int info = 0;
        zlags2_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "zlags2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlags2_basic();
    print_test_summary("zlags2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
