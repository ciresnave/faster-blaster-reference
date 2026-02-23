/* Test for clacrt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void clacrt_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c, float _Complex *s);

static void test_clacrt_basic(void) {
    TEST_SUITE("clacrt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    clacrt_(&_i0, NULL, &_i1, NULL, &_i2, NULL, NULL);
    ASSERT_TRUE(1, "clacrt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clacrt_basic();
    print_test_summary("clacrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
