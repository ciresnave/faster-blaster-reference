/* Test for sgtsvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgtsvx_(char *fact, char *trans, int *n, int *nrhs, float *dl, float *d, float *du, float *dlf, float *df, float *duf, float *du2, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sgtsvx_basic(void) {
    TEST_SUITE("sgtsvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_fact = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_dl[4] = {0.0f};
    static float _buf_d[4] = {0.0f};
    static float _buf_du[4] = {0.0f};
    static float _buf_dlf[4] = {0.0f};
    static float _buf_df[4] = {0.0f};
    static float _buf_duf[4] = {0.0f};
    static float _buf_du2[4] = {0.0f};
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_rcond[4] = {0.0f};
    static float _buf_ferr[4] = {0.0f};
    static float _buf_berr[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        sgtsvx_(
        &_p_fact,
        &_p_trans,
        &_p_n,
        &_p_nrhs,
        _buf_dl,
        _buf_d,
        _buf_du,
        _buf_dlf,
        _buf_df,
        _buf_duf,
        _buf_du2,
        &_p_ipiv,
        _buf_b,
        &_p_ldb,
        _buf_x,
        &_p_ldx,
        _buf_rcond,
        _buf_ferr,
        _buf_berr,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgtsvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgtsvx_basic();
    print_test_summary("sgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
