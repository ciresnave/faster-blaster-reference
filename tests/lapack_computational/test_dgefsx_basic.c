/* Test for dgefsx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgefsx_(char *fact, char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *info);

static void test_dgefsx_basic(void) {
    TEST_SUITE("dgefsx_ basic");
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
    char _p_equed = 'N';
    static double _buf_r[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_x[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_rcond[4] = {0.0};
    static double _buf_ferr[4] = {0.0};
    static double _buf_berr[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        dgefsx_(
        &_p_fact,
        &_p_trans,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        _buf_af,
        &_p_ldaf,
        &_p_ipiv,
        &_p_equed,
        _buf_r,
        _buf_c,
        _buf_b,
        &_p_ldb,
        _buf_x,
        &_p_ldx,
        _buf_rcond,
        _buf_ferr,
        _buf_berr,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgefsx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgefsx_basic();
    print_test_summary("dgefsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
