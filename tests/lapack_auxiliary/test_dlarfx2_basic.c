/* Test for dlarfx2_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dlarfx2_basic(void) {
    TEST_SUITE("dlarfx2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_v[4] = {0.0};
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    static double _buf_work[4] = {0.0};
        dlarfx2_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_v,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work
    );
        ASSERT_TRUE(1, "dlarfx2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarfx2_basic();
    print_test_summary("dlarfx2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
