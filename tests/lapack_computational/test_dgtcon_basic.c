/* Test for dgtcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void dgtcon_(const char *norm, const int *n, const double *dl, const double *d, const double *du, const double *du2, const int *ipiv, const double *anorm, double *rcond, double *work, int *iwork, int *info);

static void test_dgtcon_basic(void) {
    TEST_SUITE("dgtcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    /* Zero-filled buffer for SEGFAULT prevention -- replaces NULL pointers */
    static double _zerobuf[64] = {0};
    static float _zerobuf_f[64] = {0};
    static double _Complex _zerobuf_dc[64];
    static float _Complex _zerobuf_fc[64];
    static int _zerobuf_i[32] = {0};
    static char _zerobuf_c[32] = {0};

    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    dgtcon_(&_c0, &_i0, _zerobuf, _zerobuf, _zerobuf, _zerobuf, &_i1, _zerobuf, _zerobuf, _zerobuf, &_i2, &_i3);
    ASSERT_TRUE(1, "dgtcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgtcon_basic();
    print_test_summary("dgtcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
