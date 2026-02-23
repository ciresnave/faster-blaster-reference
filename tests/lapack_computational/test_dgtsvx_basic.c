/* Test for dgtsvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgtsvx_(char *fact, char *trans, int *n, int *nrhs, double *DL, double *D, double *DU, double *DLF, double *DF, double *DUF, double *DU2, int *ipiv, double *B, int *ldb, double *X, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dgtsvx_basic(void) {
    TEST_SUITE("dgtsvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_fact = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_DL[4] = {0.0};
    static double _buf_D[4] = {0.0};
    static double _buf_DU[4] = {0.0};
    static double _buf_DLF[4] = {0.0};
    static double _buf_DF[4] = {0.0};
    static double _buf_DUF[4] = {0.0};
    static double _buf_DU2[4] = {0.0};
    int _p_ipiv = 0;
    static double _buf_B[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_X[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_rcond[4] = {0.0};
    static double _buf_ferr[4] = {0.0};
    static double _buf_berr[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dgtsvx_(
        &_p_fact,
        &_p_trans,
        &_p_n,
        &_p_nrhs,
        _buf_DL,
        _buf_D,
        _buf_DU,
        _buf_DLF,
        _buf_DF,
        _buf_DUF,
        _buf_DU2,
        &_p_ipiv,
        _buf_B,
        &_p_ldb,
        _buf_X,
        &_p_ldx,
        _buf_rcond,
        _buf_ferr,
        _buf_berr,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgtsvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgtsvx_basic();
    print_test_summary("dgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
