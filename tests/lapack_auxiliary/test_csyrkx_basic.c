/* Test for csyrkx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void csyrkx_(char *uplo, char *trans, int *n, int *k, float *alpha, float *a, int *lda, float *b, int *ldb, float *beta, float *c, int *ldc);

static void test_csyrkx_basic(void) {
    TEST_SUITE("csyrkx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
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
        csyrkx_(
        &_p_uplo,
        &_p_trans,
        &_p_n,
        &_p_k,
        _buf_alpha,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_beta,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "csyrkx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_csyrkx_basic();
    print_test_summary("csyrkx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
