/* Test for slaneg_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaneg_(int *n, float *d, float *lld, float *sigma, float *pivmin, int *r);

static void test_slaneg_basic(void) {
    TEST_SUITE("slaneg_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_lld[4] = {0.0f};
    static float _buf_sigma[4] = {0.0f};
    static float _buf_pivmin[4] = {0.0f};
    int _p_r = 0;
        slaneg_(
        &_p_n,
        _buf_d,
        _buf_lld,
        _buf_sigma,
        _buf_pivmin,
        &_p_r
    );
        ASSERT_TRUE(1, "slaneg_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaneg_basic();
    print_test_summary("slaneg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
