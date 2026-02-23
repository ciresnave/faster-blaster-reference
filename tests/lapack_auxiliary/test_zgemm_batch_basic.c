/* Test for zgemm_batch_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgemm_batch_(char *transa, char *transb, int *m, int *n, int *k, float *alpha, float *a, int *lda, float *b, int *ldb, float *beta, float *c, int *ldc, int *batch_size, int *info);

static void test_zgemm_batch_basic(void) {
    TEST_SUITE("zgemm_batch_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_transa = 'N';
    char _p_transb = 'N';
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_beta[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    int _p_batch_size = 0;
    int _p_info = 0;
        zgemm_batch_(
        &_p_transa,
        &_p_transb,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_alpha,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_beta,
        _buf_c,
        &_p_ldc,
        &_p_batch_size,
        &_p_info
    );
        ASSERT_TRUE(1, "zgemm_batch_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgemm_batch_basic();
    print_test_summary("zgemm_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
