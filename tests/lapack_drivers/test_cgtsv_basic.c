/* Test for cgtsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void cgtsv_(int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *b, int *ldb, int *info);

static void test_cgtsv_basic(void) {
    TEST_SUITE("cgtsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    cgtsv_(&_i0, &_i1, NULL, NULL, NULL, NULL, &_i2, &_i3);
    ASSERT_TRUE(1, "cgtsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgtsv_basic();
    print_test_summary("cgtsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
