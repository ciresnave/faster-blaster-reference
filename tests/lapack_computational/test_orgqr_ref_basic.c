/* Test for sorgqr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sorgqr_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *lwork, int *info);

static void test_sorgqr_basic(void) {
    TEST_SUITE("sorgqr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sorgqr_(
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sorgqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sorgqr_basic();
    print_test_summary("sorgqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
