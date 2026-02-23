/* Test for zlaexc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlaexc_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);

static void test_zlaexc_basic(void) {
    TEST_SUITE("zlaexc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex x[1] = {0.0};
    double _Complex y[1] = {0.0};
    double _Complex z[1] = {0.0};
    int info = 0;
        zlaexc_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "zlaexc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaexc_basic();
    print_test_summary("zlaexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
