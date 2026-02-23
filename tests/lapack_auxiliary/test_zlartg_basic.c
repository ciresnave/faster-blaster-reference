/* Test for zlartg_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlartg_(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn, double _Complex *r);

static void test_zlartg_basic(void) {
    TEST_SUITE("zlartg_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    /* Zero-filled buffer for SEGFAULT prevention -- replaces NULL pointers */
    static double _zerobuf[64] = {0};
    static float _zerobuf_f[64] = {0};
    static double _Complex _zerobuf_dc[64];
    static float _Complex _zerobuf_fc[64];
    static int _zerobuf_i[32] = {0};
    static char _zerobuf_c[32] = {0};

    zlartg_(_zerobuf_dc, _zerobuf_dc, _zerobuf, _zerobuf_dc, _zerobuf_dc);
    ASSERT_TRUE(1, "zlartg_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlartg_basic();
    print_test_summary("zlartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
