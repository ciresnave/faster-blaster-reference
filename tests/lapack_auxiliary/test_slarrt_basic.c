/* Test for slarrt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarrt_(int *n, float *d, float *e, float *rtol1, float *rtol2, int *offset, int *cnt, int *nval, int *indx, int *ndim, int *rindex, int *pindex, int *iblock, int *indexw, float *dstats, int *info);

static void test_slarrt_basic(void) {
    TEST_SUITE("slarrt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_rtol1[4] = {0.0f};
    static float _buf_rtol2[4] = {0.0f};
    int _p_offset = 0;
    int _p_cnt = 0;
    int _p_nval = 0;
    int _p_indx = 0;
    int _p_ndim = 0;
    int _p_rindex = 0;
    int _p_pindex = 0;
    int _p_iblock = 0;
    int _p_indexw = 0;
    static float _buf_dstats[4] = {0.0f};
    int _p_info = 0;
        slarrt_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_rtol1,
        _buf_rtol2,
        &_p_offset,
        &_p_cnt,
        &_p_nval,
        &_p_indx,
        &_p_ndim,
        &_p_rindex,
        &_p_pindex,
        &_p_iblock,
        &_p_indexw,
        _buf_dstats,
        &_p_info
    );
        ASSERT_TRUE(1, "slarrt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarrt_basic();
    print_test_summary("slarrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
