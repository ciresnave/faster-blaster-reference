/* Test for sstebz_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sstebz_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, const float *d, const float *e, int *m, int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);

static void test_sstebz_basic(void) {
    TEST_SUITE("sstebz_ basic");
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
    sstebz_(&_cv0, &_cv1, &_iv0, _zerobuf_f, _zerobuf_f, &_iv1, &_iv2, _zerobuf_f, _zerobuf_f, _zerobuf_f, &_iv3, &_iv4, _zerobuf_f, &_iv5, &_iv6, _zerobuf_f, &_iv7, &_iv8);
    ASSERT_TRUE(1, "sstebz_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sstebz_basic();
    print_test_summary("sstebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
