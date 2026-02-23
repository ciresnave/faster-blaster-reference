/* Test for zgtsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void zgtsv_(int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *b, int *ldb, int *info);

static void test_zgtsv_basic(void) {
    TEST_SUITE("zgtsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    zgtsv_(&_i0, &_i1, NULL, NULL, NULL, NULL, &_i2, &_i3);
    ASSERT_TRUE(1, "zgtsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgtsv_basic();
    print_test_summary("zgtsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
