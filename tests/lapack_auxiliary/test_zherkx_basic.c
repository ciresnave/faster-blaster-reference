/* Test for zherkx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zherkx_(char *uplo, char *trans, int *n, int *k, double *alpha, double *a, int *lda, double *beta, double *c, int *ldc);

static void test_zherkx_basic(void) {
    TEST_SUITE("zherkx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_beta[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
        zherkx_(
        &_p_uplo,
        &_p_trans,
        &_p_n,
        &_p_k,
        _buf_alpha,
        _buf_a,
        &_p_lda,
        _buf_beta,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "zherkx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zherkx_basic();
    print_test_summary("zherkx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
