/* Test for slarre_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2, float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work, int *iwork, int *info);

static void test_slarre_basic(void) {
    TEST_SUITE("slarre_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    int _iv7 = 0;
    int _iv8 = 0;
    int _iv9 = 0;
    slarre_(&_cv0, &_iv0, NULL, NULL, &_iv1, &_iv2, NULL, NULL, NULL, NULL, NULL, NULL, &_iv3, &_iv4, &_iv5, NULL, NULL, NULL, &_iv6, &_iv7, NULL, NULL, NULL, &_iv8, &_iv9);
    ASSERT_TRUE(1, "slarre_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarre_basic();
    print_test_summary("slarre_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
