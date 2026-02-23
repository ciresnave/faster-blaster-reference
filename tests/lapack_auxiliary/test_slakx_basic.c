/* Test for slakx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slakx_(int *n, float *d, float *e, int *k, float *c, float *s, float *xmin, float *xmax);

static void test_slakx_basic(void) {
    TEST_SUITE("slakx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    int _p_k = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_xmin[4] = {0.0f};
    static float _buf_xmax[4] = {0.0f};
        slakx_(
        &_p_n,
        _buf_d,
        _buf_e,
        &_p_k,
        _buf_c,
        _buf_s,
        _buf_xmin,
        _buf_xmax
    );
        ASSERT_TRUE(1, "slakx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slakx_basic();
    print_test_summary("slakx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
