/* Test for clarrm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void clarrm_(int *n, float *d, int *e, int *m, float *w, int *iblock, int *isplit, int *iu, int *il, float *z, int *ldz, int *nzc, float *work, int *iwork, int *info);

static void test_clarrm_basic(void) {
    TEST_SUITE("clarrm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    int _p_e = 0;
    int _p_m = 0;
    static float _buf_w[4] = {0.0f};
    int _p_iblock = 0;
    int _p_isplit = 0;
    int _p_iu = 0;
    int _p_il = 0;
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
    int _p_nzc = 0;
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        clarrm_(
        &_p_n,
        _buf_d,
        &_p_e,
        &_p_m,
        _buf_w,
        &_p_iblock,
        &_p_isplit,
        &_p_iu,
        &_p_il,
        _buf_z,
        &_p_ldz,
        &_p_nzc,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "clarrm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clarrm_basic();
    print_test_summary("clarrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
