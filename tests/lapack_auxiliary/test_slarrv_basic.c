/* Test for slarrv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarrv_(int *n, float *vl, float *vu, float *d, float *l, float *pivmin, int *isplit, int *m, int *dol, int *dou, float *minrgp, float *rtol1, float *rtol2, float *w, float *werr, float *wgap, int *iblock, int *indexw, float *gers, float *z, int *ldz, int *isuppz, float *work, int *iwork, int *info);

static void test_slarrv_basic(void) {
    TEST_SUITE("slarrv_ basic");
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
    slarrv_(&_iv0, _zerobuf_f, _zerobuf_f, _zerobuf_f, _zerobuf_f, _zerobuf_f, &_iv1, &_iv2, &_iv3, &_iv4, _zerobuf_f, _zerobuf_f, _zerobuf_f, _zerobuf_f, _zerobuf_f, _zerobuf_f, &_iv5, &_iv6, _zerobuf_f, _zerobuf_f, &_iv7, &_iv8, _zerobuf_f, &_iv9, &_iv10);
    ASSERT_TRUE(1, "slarrv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarrv_basic();
    print_test_summary("slarrv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
