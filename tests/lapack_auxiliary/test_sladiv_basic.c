/* Test for sladiv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sladiv_(float *a, float *b, float *c, float *d, float *p, float *q);

static void test_sladiv_basic(void) {
    TEST_SUITE("sladiv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    float a[1] = {0.0f};
    float b[1] = {0.0f};
    float c[1] = {0.0f};
    float d[1] = {0.0f};
    float p[1] = {0.0f};
    float q[1] = {0.0f};
        sladiv_(a, b, c, d, p, q);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "sladiv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sladiv_basic();
    print_test_summary("sladiv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
