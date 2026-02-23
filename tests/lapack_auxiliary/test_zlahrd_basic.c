/* Test for zlahrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void zlahrd_(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau, double _Complex *t, int *ldt, double _Complex *y, int *ldy);

static void test_zlahrd_basic(void) {
    TEST_SUITE("zlahrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    int _i4 = 0;
    int _i5 = 0;
    zlahrd_(&_i0, &_i1, &_i2, NULL, &_i3, NULL, NULL, &_i4, NULL, &_i5);
    ASSERT_TRUE(1, "zlahrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlahrd_basic();
    print_test_summary("zlahrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
