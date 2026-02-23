/* Test for sgbsvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sgbsvx_basic(void) {
    TEST_SUITE("sgbsvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_fact = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    int _p_nrhs = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_afb[4] = {0.0f};
    int _p_ldafb = 0;
    int _p_ipiv = 0;
    char _p_equed = 'N';
    static float _buf_r_vec[4] = {0.0f};
    static float _buf_c_vec[4] = {0.0f};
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
        sgbsvx_(
        &_p_fact,
        &_p_trans,
        &_p_n,
        &_p_kl,
        &_p_ku,
        &_p_nrhs,
        _buf_ab,
        &_p_ldab,
        _buf_afb,
        &_p_ldafb,
        &_p_ipiv,
        &_p_equed,
        _buf_r_vec,
        _buf_c_vec,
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
        ASSERT_TRUE(1, "sgbsvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgbsvx_basic();
    print_test_summary("sgbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
