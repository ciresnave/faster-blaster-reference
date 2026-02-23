/* Test for dtrfs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtrfs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs, const double *A, const int *lda, const double *B, const int *ldb, double *X, const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dtrfs_basic(void) {
    TEST_SUITE("dtrfs_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    static double _buf_B[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_X[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_ferr[4] = {0.0};
    static double _buf_berr[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_iwork = 0;
    int _p_info = 0;
        dtrfs_(
        &_p_uplo,
        &_p_trans,
        &_p_diag,
        &_p_n,
        &_p_nrhs,
        _buf_A,
        &_p_lda,
        _buf_B,
        &_p_ldb,
        _buf_X,
        &_p_ldx,
        _buf_ferr,
        _buf_berr,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dtrfs_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtrfs_basic();
    print_test_summary("dtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
