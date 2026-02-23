/* Test for snstb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void snstb_(int *n, int *kd, float *ab, int *ldab, float *norm);

static void test_snstb_basic(void) {
    TEST_SUITE("snstb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kd = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_norm[4] = {0.0f};
        snstb_(
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab,
        _buf_norm
    );
        ASSERT_TRUE(1, "snstb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_snstb_basic();
    print_test_summary("snstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
