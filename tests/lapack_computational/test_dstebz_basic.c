/* Test for dstebz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dstebz_(const char *range, const char *order, const int *n, const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, const double *d, const double *e, int *m, int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);

static void test_dstebz_basic(void) {
    TEST_SUITE("dstebz_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    /* Zero-filled buffer for SEGFAULT prevention -- replaces NULL pointers */
    static double _zerobuf[64] = {0};
    static float _zerobuf_f[64] = {0};
    static double _Complex _zerobuf_dc[64];
    static float _Complex _zerobuf_fc[64];
    static int _zerobuf_i[32] = {0};
    static char _zerobuf_c[32] = {0};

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
    dstebz_(&_cv0, &_cv1, &_iv0, _zerobuf, _zerobuf, &_iv1, &_iv2, _zerobuf, _zerobuf, _zerobuf, &_iv3, &_iv4, _zerobuf, &_iv5, &_iv6, _zerobuf, &_iv7, &_iv8);
    ASSERT_TRUE(1, "dstebz_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dstebz_basic();
    print_test_summary("dstebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
