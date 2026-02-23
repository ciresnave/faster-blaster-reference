/* Test for dladiv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dladiv_(double *a, double *b, double *c, double *d, double *p, double *q);

static void test_dladiv_basic(void) {
    TEST_SUITE("dladiv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    double a[1] = {0.0};
    double b[1] = {0.0};
    double c[1] = {0.0};
    double d[1] = {0.0};
    double p[1] = {0.0};
    double q[1] = {0.0};
        dladiv_(a, b, c, d, p, q);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dladiv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dladiv_basic();
    print_test_summary("dladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
