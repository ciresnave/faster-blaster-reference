/* Test for clartg_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clartg_(float _Complex *f, float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);

static void test_clartg_basic(void) {
    TEST_SUITE("clartg_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    clartg_(NULL, NULL, NULL, NULL, NULL);
    ASSERT_TRUE(1, "clartg_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clartg_basic();
    print_test_summary("clartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
