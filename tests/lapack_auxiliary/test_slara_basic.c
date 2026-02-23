/* Test for slara_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slara_(int *itype, int *n, float *a, int *lda, float *b, float *tau, float *c, float *vjp, float *work, float *rcond);

static void test_slara_basic(void) {
    TEST_SUITE("slara_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_itype = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_vjp[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
        slara_(
        &_p_itype,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        _buf_tau,
        _buf_c,
        _buf_vjp,
        _buf_work,
        _buf_rcond
    );
        ASSERT_TRUE(1, "slara_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slara_basic();
    print_test_summary("slara_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
