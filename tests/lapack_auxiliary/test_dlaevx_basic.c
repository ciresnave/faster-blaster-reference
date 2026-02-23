/* Test for dlaevx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaevx_(int *n, double *d, double *e, double *e2, int *m, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);

static void test_dlaevx_basic(void) {
    TEST_SUITE("dlaevx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_e2[4] = {0.0};
    int _p_m = 0;
    static double _buf_w[4] = {0.0};
    int _p_iblock = 0;
    int _p_isplit = 0;
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dlaevx_(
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
        ASSERT_TRUE(1, "dlaevx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaevx_basic();
    print_test_summary("dlaevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
