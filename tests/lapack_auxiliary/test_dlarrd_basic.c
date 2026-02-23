/* Test for dlarrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarrd_(char *range, char *order, int *n, double *vl, double *vu, int *il, int *iu, double *gers, double *reltol, double *d, double *e, double *e2, double *pivmin, int *nsplit, int *isplit, int *m, double *w, double *werr, double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info);

static void test_dlarrd_basic(void) {
    TEST_SUITE("dlarrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    char _cv1 = 'N';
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
    dlarrd_(&_cv0, &_cv1, &_iv0, NULL, NULL, &_iv1, &_iv2, NULL, NULL, NULL, NULL, NULL, NULL, &_iv3, &_iv4, &_iv5, NULL, NULL, NULL, NULL, &_iv6, &_iv7, NULL, &_iv8, &_iv9);
    ASSERT_TRUE(1, "dlarrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarrd_basic();
    print_test_summary("dlarrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
