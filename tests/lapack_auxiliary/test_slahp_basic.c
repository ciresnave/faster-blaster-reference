/* Test for slahp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahp_(int *n, int *k, float *a, int *lda, float *tau, float *y, int *ldy, int *info);

static void test_slahp_basic(void) {
    TEST_SUITE("slahp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_y[4] = {0.0f};
    int _p_ldy = 0;
    int _p_info = 0;
        slahp_(
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_y,
        &_p_ldy,
        &_p_info
    );
        ASSERT_TRUE(1, "slahp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahp_basic();
    print_test_summary("slahp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
