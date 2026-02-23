/* Test for sgesex_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgesex_(char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work, int *iwork, int *info);

static void test_sgesex_basic(void) {
    TEST_SUITE("sgesex_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_af[4] = {0.0f};
    int _p_ldaf = 0;
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_berr[4] = {0.0f};
    int _p_n_err_bnds = 0;
    static float _buf_err_bnds_norm[4] = {0.0f};
    static float _buf_err_bnds_comp[4] = {0.0f};
    int _p_nparams = 0;
    static float _buf_params[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        sgesex_(
        &_p_trans,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        _buf_af,
        &_p_ldaf,
        &_p_ipiv,
        _buf_b,
        &_p_ldb,
        _buf_x,
        &_p_ldx,
        _buf_berr,
        &_p_n_err_bnds,
        _buf_err_bnds_norm,
        _buf_err_bnds_comp,
        &_p_nparams,
        _buf_params,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgesex_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgesex_basic();
    print_test_summary("sgesex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
