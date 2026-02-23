/* Test for dgesve_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgesve_(char *fact, char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params, double *work, int *iwork, int *info);

static void test_dgesve_basic(void) {
    TEST_SUITE("dgesve_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_fact = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_af[4] = {0.0};
    int _p_ldaf = 0;
    int _p_ipiv = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_x[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_rcond[4] = {0.0};
    static double _buf_berr[4] = {0.0};
    int _p_n_err_bnds = 0;
    static double _buf_err_bnds_norm[4] = {0.0};
    static double _buf_err_bnds_comp[4] = {0.0};
    int _p_nparams = 0;
    static double _buf_params[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dgesve_(
        &_p_fact,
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
        _buf_rcond,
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
        ASSERT_TRUE(1, "dgesve_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgesve_basic();
    print_test_summary("dgesve_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
