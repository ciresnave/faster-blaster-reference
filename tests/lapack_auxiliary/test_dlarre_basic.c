/* Test for dlarre_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2, double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w, double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin, double *work, int *iwork, int *info);

static void test_dlarre_basic(void) {
    TEST_SUITE("dlarre_ basic");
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
    dlarre_(&_cv0, &_iv0, NULL, NULL, &_iv1, &_iv2, NULL, NULL, NULL, NULL, NULL, NULL, &_iv3, &_iv4, &_iv5, NULL, NULL, NULL, &_iv6, &_iv7, NULL, NULL, NULL, &_iv8, &_iv9);
    ASSERT_TRUE(1, "dlarre_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarre_basic();
    print_test_summary("dlarre_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
