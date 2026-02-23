/* Test for slahd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahd_(int *m, int *n, float *d, float *scale, float *norm, int *info);

static void test_slahd_basic(void) {
    TEST_SUITE("slahd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_scale[4] = {0.0f};
    static float _buf_norm[4] = {0.0f};
    int _p_info = 0;
        slahd_(
        &_p_m,
        &_p_n,
        _buf_d,
        _buf_scale,
        _buf_norm,
        &_p_info
    );
        ASSERT_TRUE(1, "slahd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahd_basic();
    print_test_summary("slahd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
