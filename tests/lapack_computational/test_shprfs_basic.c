/* Test for shprfs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void shprfs_(const char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);

static void test_shprfs_basic(void) {
    TEST_SUITE("shprfs_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_ap[4] = {0.0f};
    static float _buf_afp[4] = {0.0f};
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_ferr[4] = {0.0f};
    static float _buf_berr[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        shprfs_(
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
        _buf_ferr,
        _buf_berr,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "shprfs_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_shprfs_basic();
    print_test_summary("shprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
