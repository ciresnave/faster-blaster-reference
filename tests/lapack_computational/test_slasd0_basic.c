/* Test for slasd0_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasd0_(const int *n, const int *sqre, float *d, const float *e, float *u, const int *ldu, float *vt, const int *ldvt, const int *smlsiz, int *iwork, float *work, int *info);

static void test_slasd0_basic(void) {
    TEST_SUITE("slasd0_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_sqre = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_vt[4] = {0.0f};
    int _p_ldvt = 0;
    int _p_smlsiz = 0;
    int _p_iwork = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slasd0_(
        &_p_n,
        &_p_sqre,
        _buf_d,
        _buf_e,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_ldvt,
        &_p_smlsiz,
        &_p_iwork,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slasd0_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasd0_basic();
    print_test_summary("slasd0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
