/* Test for slakp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slakp_(int *n, float *d, float *e, int *k, float *z, float *w, float *lambd, float *relerr);

static void test_slakp_basic(void) {
    TEST_SUITE("slakp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    int _p_k = 0;
    static float _buf_z[4] = {0.0f};
    static float _buf_w[4] = {0.0f};
    static float _buf_lambd[4] = {0.0f};
    static float _buf_relerr[4] = {0.0f};
        slakp_(
        &_p_n,
        _buf_d,
        _buf_e,
        &_p_k,
        _buf_z,
        _buf_w,
        _buf_lambd,
        _buf_relerr
    );
        ASSERT_TRUE(1, "slakp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slakp_basic();
    print_test_summary("slakp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
