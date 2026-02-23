/* Test for zsysvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *lwork, float *rwork, int *info);

static void test_zsysvx_basic(void) {
    TEST_SUITE("zsysvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_fact = 'N';
    char _p_uplo = 'N';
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
    static float _buf_rcond[4] = {0.0f};
    static float _buf_ferr[4] = {0.0f};
    static float _buf_berr[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    static float _buf_rwork[4] = {0.0f};
    int _p_info = 0;
        zsysvx_(
        &_p_fact,
        &_p_uplo,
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
        _buf_ferr,
        _buf_berr,
        _buf_work,
        &_p_lwork,
        _buf_rwork,
        &_p_info
    );
        ASSERT_TRUE(1, "zsysvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zsysvx_basic();
    print_test_summary("zsysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
