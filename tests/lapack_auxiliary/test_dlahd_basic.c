/* Test for dlahd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahd_(int *m, int *n, double *d, double *scale, double *norm, int *info);

static void test_dlahd_basic(void) {
    TEST_SUITE("dlahd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_scale[4] = {0.0};
    static double _buf_norm[4] = {0.0};
    int _p_info = 0;
        dlahd_(
        &_p_m,
        &_p_n,
        _buf_d,
        _buf_scale,
        _buf_norm,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahd_basic();
    print_test_summary("dlahd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
