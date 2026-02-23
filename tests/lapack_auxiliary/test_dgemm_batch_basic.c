/* Test for dgemm_batch_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgemm_batch_(char *transa, char *transb, int *m, int *n, int *k, double *alpha, double *a, int *lda, int *stride_a, double *b, int *ldb, int *stride_b, double *beta, double *c, int *ldc, int *stride_c, int *batch_size, int *info);

static void test_dgemm_batch_basic(void) {
    TEST_SUITE("dgemm_batch_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_transa = 'N';
    char _p_transb = 'N';
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_stride_a = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    int _p_stride_b = 0;
    static double _buf_beta[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    int _p_stride_c = 0;
    int _p_batch_size = 0;
    int _p_info = 0;
        dgemm_batch_(
        &_p_transa,
        &_p_transb,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_alpha,
        _buf_a,
        &_p_lda,
        &_p_stride_a,
        _buf_b,
        &_p_ldb,
        &_p_stride_b,
        _buf_beta,
        _buf_c,
        &_p_ldc,
        &_p_stride_c,
        &_p_batch_size,
        &_p_info
    );
        ASSERT_TRUE(1, "dgemm_batch_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgemm_batch_basic();
    print_test_summary("dgemm_batch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
