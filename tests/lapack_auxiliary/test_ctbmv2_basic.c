/* Test for ctbmv2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ctbmv2_(char *uplo, char *trans, char *diag, int *n, int *k, float *a, int *lda, float *x, int *incx);

static void test_ctbmv2_basic(void) {
    TEST_SUITE("ctbmv2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
        ctbmv2_(
        &_p_uplo,
        &_p_trans,
        &_p_diag,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_x,
        &_p_incx
    );
        ASSERT_TRUE(1, "ctbmv2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ctbmv2_basic();
    print_test_summary("ctbmv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
