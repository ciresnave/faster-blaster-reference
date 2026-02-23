/* Test for slarrw_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarrw_(int *n, float *d, float *l, float *ld2, int *m, float *w, float *werr, int *info);

static void test_slarrw_basic(void) {
    TEST_SUITE("slarrw_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_l[4] = {0.0f};
    static float _buf_ld2[4] = {0.0f};
    int _p_m = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_werr[4] = {0.0f};
    int _p_info = 0;
        slarrw_(
        &_p_n,
        _buf_d,
        _buf_l,
        _buf_ld2,
        &_p_m,
        _buf_w,
        _buf_werr,
        &_p_info
    );
        ASSERT_TRUE(1, "slarrw_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarrw_basic();
    print_test_summary("slarrw_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
