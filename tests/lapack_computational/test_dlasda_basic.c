/* Test for dlasda_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasda_(int *icompq, int *smlsiz, int *n, int *sqre, double *d, double *e, double *u, int *ldu, double *vt, int *ldvt, int *k, double *difl, double *difr, double *z, double *zw, double *work, int *iwork, int *info);

static void test_dlasda_basic(void) {
    TEST_SUITE("dlasda_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_icompq = 0;
    int _p_smlsiz = 0;
    int _p_n = 0;
    int _p_sqre = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_vt[4] = {0.0};
    int _p_ldvt = 0;
    int _p_k = 0;
    static double _buf_difl[4] = {0.0};
    static double _buf_difr[4] = {0.0};
    static double _buf_z[4] = {0.0};
    static double _buf_zw[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dlasda_(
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
        ASSERT_TRUE(1, "dlasda_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasda_basic();
    print_test_summary("dlasda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
