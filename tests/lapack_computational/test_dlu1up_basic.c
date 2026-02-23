/* Test for dlu1up_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlu1up_(int *m, int *n, double *lu, int *ldu, double *y, int *k, int *info);

static void test_dlu1up_basic(void) {
    TEST_SUITE("dlu1up_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_lu[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_y[4] = {0.0};
    int _p_k = 0;
    int _p_info = 0;
        dlu1up_(
        &_p_m,
        &_p_n,
        _buf_lu,
        &_p_ldu,
        _buf_y,
        &_p_k,
        &_p_info
    );
        ASSERT_TRUE(1, "dlu1up_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlu1up_basic();
    print_test_summary("dlu1up_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
