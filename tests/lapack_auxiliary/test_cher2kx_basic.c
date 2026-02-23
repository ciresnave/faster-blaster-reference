/* Test for cher2kx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cher2kx_(char *uplo, char *trans, int *n, int *k, float *alpha, float *x, int *ldx, float *y, int *ldy, float *beta, float *c, int *ldc);

static void test_cher2kx_basic(void) {
    TEST_SUITE("cher2kx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    int _p_ldx = 0;
    static float _buf_y[4] = {0.0f};
    int _p_ldy = 0;
    static float _buf_beta[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
        cher2kx_(
        &_p_uplo,
        &_p_trans,
        &_p_n,
        &_p_k,
        _buf_alpha,
        _buf_x,
        &_p_ldx,
        _buf_y,
        &_p_ldy,
        _buf_beta,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "cher2kx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cher2kx_basic();
    print_test_summary("cher2kx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
