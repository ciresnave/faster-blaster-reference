/* Test for slactx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slactx_(int *n, float *a, int *lda, float *d, float *b, int *ldb, int *info);

static void test_slactx_basic(void) {
    TEST_SUITE("slactx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        slactx_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_d,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "slactx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slactx_basic();
    print_test_summary("slactx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
