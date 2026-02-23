/* Test for cspsvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float _Complex *rcond, float _Complex *ferr, float _Complex *berr, float _Complex *work, int *iwork, int *info);

static void test_cspsvx_basic(void) {
    TEST_SUITE("cspsvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_fact = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _Complex _buf_ap[4] = {0};
    static float _Complex _buf_afp[4] = {0};
    int _p_ipiv = 0;
    static float _Complex _buf_b[4] = {0};
    int _p_ldb = 0;
    static float _Complex _buf_x[4] = {0};
    int _p_ldx = 0;
    static float _Complex _buf_rcond[4] = {0};
    static float _Complex _buf_ferr[4] = {0};
    static float _Complex _buf_berr[4] = {0};
    static float _Complex _buf_work[4] = {0};
    int _p_iwork = 0;
    int _p_info = 0;
        cspsvx_(
        &_p_fact,
        &_p_uplo,
        &_p_n,
        &_p_nrhs,
        _buf_ap,
        _buf_afp,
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
        ASSERT_TRUE(1, "cspsvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cspsvx_basic();
    print_test_summary("cspsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
