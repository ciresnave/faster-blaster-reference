/* Test for zlacn2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlacn2_(int *n, double *v, double *x, double *est, int *kase, int *isave);

static void test_zlacn2_basic(void) {
    TEST_SUITE("zlacn2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_v[4] = {0.0};
    static double _buf_x[4] = {0.0};
    static double _buf_est[4] = {0.0};
    int _p_kase = 0;
    int _p_isave = 0;
        zlacn2_(
        &_p_n,
        _buf_v,
        _buf_x,
        _buf_est,
        &_p_kase,
        &_p_isave
    );
        ASSERT_TRUE(1, "zlacn2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlacn2_basic();
    print_test_summary("zlacn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
