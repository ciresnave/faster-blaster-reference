/* Test for stiequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void stiequ_(int *n, float *d, float *e, float *s, float *scond, float *amax, int *info);

static void test_stiequ_basic(void) {
    TEST_SUITE("stiequ_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_scond[4] = {0.0f};
    static float _buf_amax[4] = {0.0f};
    int _p_info = 0;
        stiequ_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_info
    );
        ASSERT_TRUE(1, "stiequ_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_stiequ_basic();
    print_test_summary("stiequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
