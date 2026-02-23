/* Test for dlar1v_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void dlar1v_(int *n, int *b1, int *bn, double *lamb, double *d, double *l, double *ld, double *lld, double *pivmin, double *gaptol, double *z, int *wantnc, int *negcnt, double *ztz, double *mingma, int *r, int *isuppz, double *work);

static void test_dlar1v_basic(void) {
    TEST_SUITE("dlar1v_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    int _i4 = 0;
    int _i5 = 0;
    int _i6 = 0;
    dlar1v_(&_i0, &_i1, &_i2, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &_i3, &_i4, NULL, NULL, &_i5, &_i6, NULL);
    ASSERT_TRUE(1, "dlar1v_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlar1v_basic();
    print_test_summary("dlar1v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
