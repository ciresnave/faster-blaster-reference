/* Test for sgtcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void sgtcon_(const char *norm, const int *n, const float *dl, const float *d, const float *du, const float *du2, const int *ipiv, const float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_sgtcon_basic(void) {
    TEST_SUITE("sgtcon_ basic");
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
    sgtcon_(&_c0, &_i0, _zerobuf_f, _zerobuf_f, _zerobuf_f, _zerobuf_f, &_i1, _zerobuf_f, _zerobuf_f, _zerobuf_f, &_i2, &_i3);
    ASSERT_TRUE(1, "sgtcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgtcon_basic();
    print_test_summary("sgtcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
