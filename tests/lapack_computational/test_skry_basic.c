/* Test for skry_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void skry_(int *n, float *a, int *lda, float *x, int *incx, float *y, int *incy, int *k, float *aky, int *ldaky, float *rcond, float *work, int *info);

static void test_skry_basic(void) {
    TEST_SUITE("skry_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_y[4] = {0.0f};
    int _p_incy = 0;
    int _p_k = 0;
    static float _buf_aky[4] = {0.0f};
    int _p_ldaky = 0;
    static float _buf_rcond[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        skry_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_x,
        &_p_incx,
        _buf_y,
        &_p_incy,
        &_p_k,
        _buf_aky,
        &_p_ldaky,
        _buf_rcond,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "skry_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_skry_basic();
    print_test_summary("skry_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
