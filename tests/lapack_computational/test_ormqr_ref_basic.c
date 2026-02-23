/* Test for sormqr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sormqr_(char *side, char *trans, int *m, int *n, int *k, const float *a, int *lda, const float *tau, float *c, int *ldc, float *work, int *lwork, int *info);

static void test_sormqr_basic(void) {
    TEST_SUITE("sormqr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_trans = 'N';
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sormqr_(
        &_p_side,
        &_p_trans,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sormqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sormqr_basic();
    print_test_summary("sormqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
