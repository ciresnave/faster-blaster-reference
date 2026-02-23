/* Test for slar1v_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void slar1v_(int *n, int *b1, int *bn, float *lamb, float *d, float *l, float *ld, float *lld, float *pivmin, float *gaptol, float *z, int *wantnc, int *negcnt, float *ztz, float *mingma, int *r, int *isuppz, float *work);

static void test_slar1v_basic(void) {
    TEST_SUITE("slar1v_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    int _i4 = 0;
    int _i5 = 0;
    int _i6 = 0;
    slar1v_(&_i0, &_i1, &_i2, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &_i3, &_i4, NULL, NULL, &_i5, &_i6, NULL);
    ASSERT_TRUE(1, "slar1v_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slar1v_basic();
    print_test_summary("slar1v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
