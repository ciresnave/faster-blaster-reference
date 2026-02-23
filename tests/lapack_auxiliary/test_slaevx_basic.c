/* Test for slaevx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaevx_(int *n, float *d, float *e, float *e2, int *m, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);

static void test_slaevx_basic(void) {
    TEST_SUITE("slaevx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_e2[4] = {0.0f};
    int _p_m = 0;
    static float _buf_w[4] = {0.0f};
    int _p_iblock = 0;
    int _p_isplit = 0;
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        slaevx_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_e2,
        &_p_m,
        _buf_w,
        &_p_iblock,
        &_p_isplit,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "slaevx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaevx_basic();
    print_test_summary("slaevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
