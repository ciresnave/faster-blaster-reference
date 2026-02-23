/* Test for slasda_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasda_(int *icompq, int *smlsiz, int *n, int *sqre, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt, int *k, float *difl, float *difr, float *z, float *zw, float *work, int *iwork, int *info);

static void test_slasda_basic(void) {
    TEST_SUITE("slasda_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_smlsiz = 0;
    int _p_n = 0;
    int _p_sqre = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_vt[4] = {0.0f};
    int _p_ldvt = 0;
    int _p_k = 0;
    static float _buf_difl[4] = {0.0f};
    static float _buf_difr[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    static float _buf_zw[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        slasda_(
        &_p_icompq,
        &_p_smlsiz,
        &_p_n,
        &_p_sqre,
        _buf_d,
        _buf_e,
        _buf_u,
        &_p_ldu,
        _buf_vt,
        &_p_ldvt,
        &_p_k,
        _buf_difl,
        _buf_difr,
        _buf_z,
        _buf_zw,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "slasda_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasda_basic();
    print_test_summary("slasda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
