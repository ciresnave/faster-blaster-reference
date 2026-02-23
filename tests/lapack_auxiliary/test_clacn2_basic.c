/* Test for clacn2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void clacn2_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase, int *iseed);

static void test_clacn2_basic(void) {
    TEST_SUITE("clacn2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _Complex _buf_v[4] = {0};
    static float _Complex _buf_x[4] = {0};
    static float _buf_est[4] = {0.0f};
    int _p_kase = 0;
    int _p_iseed = 0;
        clacn2_(
        &_p_n,
        _buf_v,
        _buf_x,
        _buf_est,
        &_p_kase,
        &_p_iseed
    );
        ASSERT_TRUE(1, "clacn2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clacn2_basic();
    print_test_summary("clacn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
