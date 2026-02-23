/* Test for dlacnv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlacnv_(int *n, double *v, double *w, double *cond);

static void test_dlacnv_basic(void) {
    TEST_SUITE("dlacnv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_v[4] = {0.0};
    static double _buf_w[4] = {0.0};
    static double _buf_cond[4] = {0.0};
        dlacnv_(
        &_p_n,
        _buf_v,
        _buf_w,
        _buf_cond
    );
        ASSERT_TRUE(1, "dlacnv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlacnv_basic();
    print_test_summary("dlacnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
