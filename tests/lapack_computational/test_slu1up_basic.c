/* Test for slu1up_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slu1up_(int *m, int *n, float *lu, int *ldu, float *y, int *k, int *info);

static void test_slu1up_basic(void) {
    TEST_SUITE("slu1up_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_lu[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_y[4] = {0.0f};
    int _p_k = 0;
    int _p_info = 0;
        slu1up_(
        &_p_m,
        &_p_n,
        _buf_lu,
        &_p_ldu,
        _buf_y,
        &_p_k,
        &_p_info
    );
        ASSERT_TRUE(1, "slu1up_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slu1up_basic();
    print_test_summary("slu1up_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
