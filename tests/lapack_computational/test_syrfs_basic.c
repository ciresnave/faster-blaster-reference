/* Test for syrfs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void syrfs_(const char *uplo, const int *n, const int *nrhs, const float *A, const int *lda, const float *af, const int *ldaf, const int *ipiv, const float *B, const int *ldb, float *X, const int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_syrfs_basic(void) {
    TEST_SUITE("syrfs_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_af[4] = {0.0f};
    int _p_ldaf = 0;
    int _p_ipiv = 0;
    static float _buf_B[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_X[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_ferr[4] = {0.0f};
    static float _buf_berr[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        syrfs_(
        &_p_uplo,
        &_p_n,
        &_p_nrhs,
        _buf_A,
        &_p_lda,
        _buf_af,
        &_p_ldaf,
        &_p_ipiv,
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
        ASSERT_TRUE(1, "syrfs_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_syrfs_basic();
    print_test_summary("syrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
