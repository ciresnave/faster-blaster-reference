/* Test for slacnv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slacnv_(int *n, float *v, float *w, float *cond);

static void test_slacnv_basic(void) {
    TEST_SUITE("slacnv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_v[4] = {0.0f};
    static float _buf_w[4] = {0.0f};
    static float _buf_cond[4] = {0.0f};
        slacnv_(
        &_p_n,
        _buf_v,
        _buf_w,
        _buf_cond
    );
        ASSERT_TRUE(1, "slacnv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slacnv_basic();
    print_test_summary("slacnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
