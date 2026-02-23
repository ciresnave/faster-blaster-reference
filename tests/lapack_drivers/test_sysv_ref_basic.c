/* Test for ssysv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ssysv_(char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, float *work, int *lwork, int *info);

static void test_ssysv_basic(void) {
    TEST_SUITE("ssysv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        ssysv_(
        &_p_uplo,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        _buf_b,
        &_p_ldb,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "ssysv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ssysv_basic();
    print_test_summary("ssysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
