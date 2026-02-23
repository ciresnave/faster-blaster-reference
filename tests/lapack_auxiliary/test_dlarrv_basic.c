/* Test for dlarrv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarrv_(int *n, double *vl, double *vu, double *d, double *l, double *pivmin, int *isplit, int *m, int *dol, int *dou, double *minrgp, double *rtol1, double *rtol2, double *w, double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *z, int *ldz, int *isuppz, double *work, int *iwork, int *info);

static void test_dlarrv_basic(void) {
    TEST_SUITE("dlarrv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    /* Zero-filled buffer for SEGFAULT prevention -- replaces NULL pointers */
    static double _zerobuf[64] = {0};
    static float _zerobuf_f[64] = {0};
    static double _Complex _zerobuf_dc[64];
    static float _Complex _zerobuf_fc[64];
    static int _zerobuf_i[32] = {0};
    static char _zerobuf_c[32] = {0};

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
    int _iv10 = 0;
    dlarrv_(&_iv0, _zerobuf, _zerobuf, _zerobuf, _zerobuf, _zerobuf, &_iv1, &_iv2, &_iv3, &_iv4, _zerobuf, _zerobuf, _zerobuf, _zerobuf, _zerobuf, _zerobuf, &_iv5, &_iv6, _zerobuf, _zerobuf, &_iv7, &_iv8, _zerobuf, &_iv9, &_iv10);
    ASSERT_TRUE(1, "dlarrv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarrv_basic();
    print_test_summary("dlarrv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
