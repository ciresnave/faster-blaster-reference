/* Test for clahrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void clahrd_(int *n, int *k, int *nb, float _Complex *a, int *lda, float _Complex *tau, float _Complex *t, int *ldt, float _Complex *y, int *ldy);

static void test_clahrd_basic(void) {
    TEST_SUITE("clahrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    int _i4 = 0;
    int _i5 = 0;
    clahrd_(&_i0, &_i1, &_i2, NULL, &_i3, NULL, NULL, &_i4, NULL, &_i5);
    ASSERT_TRUE(1, "clahrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clahrd_basic();
    print_test_summary("clahrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
