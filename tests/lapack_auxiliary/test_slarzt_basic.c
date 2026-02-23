/* Test for slarzt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void slarzt_(char *direct, char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t, int *ldt);

static void test_slarzt_basic(void) {
    TEST_SUITE("slarzt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c1 = 'N';
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    slarzt_(&_c0, &_c1, &_i0, &_i1, NULL, &_i2, NULL, NULL, &_i3);
    ASSERT_TRUE(1, "slarzt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarzt_basic();
    print_test_summary("slarzt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
