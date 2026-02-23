/* Test for zsyr2kx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zsyr2kx_(const char *uplo, const char *trans, const int *n, const int *k, const double *alpha, const double *a, const int *lda, const double *b, const int *ldb, const double *beta, double *c, const int *ldc);

static void test_zsyr2kx_basic(void) {
    TEST_SUITE("zsyr2kx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_alpha[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_beta[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
        zsyr2kx_(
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
        ASSERT_TRUE(1, "zsyr2kx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zsyr2kx_basic();
    print_test_summary("zsyr2kx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
