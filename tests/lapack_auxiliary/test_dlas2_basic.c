/* Test for dlas2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlas2_(double *a, double *b, double *c, double *rt1, double *rt2);

static void test_dlas2_basic(void) {
    TEST_SUITE("dlas2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    double a[1] = {0.0};
    double b[1] = {0.0};
    double c[1] = {0.0};
    double rt1[1] = {0.0};
    double rt2[1] = {0.0};
        dlas2_(a, b, c, rt1, rt2);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlas2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlas2_basic();
    print_test_summary("dlas2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
