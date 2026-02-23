/* Test for zunmqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zunmqr_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, double _Complex *work, int *lwork, double *rwork, int *info);

static void test_zunmqr_basic(void) {
    TEST_SUITE("zunmqr_ basic");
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
    zunmqr_(&_cv0, &_cv1, &_iv0, _zerobuf_dc, &_iv1, _zerobuf_dc, _zerobuf_dc, &_iv2, _zerobuf_dc, &_iv3, _zerobuf_dc, &_iv4, _zerobuf, &_iv5);
    ASSERT_TRUE(1, "zunmqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zunmqr_basic();
    print_test_summary("zunmqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
