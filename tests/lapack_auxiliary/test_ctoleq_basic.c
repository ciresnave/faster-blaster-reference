/* Test for ctoleq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ctoleq_(int *n, float *r, float *c, float *tol, float *info_val);

static void test_ctoleq_basic(void) {
    TEST_SUITE("ctoleq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_r[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_tol[4] = {0.0f};
    static float _buf_info_val[4] = {0.0f};
        ctoleq_(
        &_p_n,
        _buf_r,
        _buf_c,
        _buf_tol,
        _buf_info_val
    );
        ASSERT_TRUE(1, "ctoleq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ctoleq_basic();
    print_test_summary("ctoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
