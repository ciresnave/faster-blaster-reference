/* Test for slahb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahb_(int *n, int *nb, float *a, int *lda, float *tau, float *t, int *ldt, float *work, int *info);

static void test_slahb_basic(void) {
    TEST_SUITE("slahb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_nb = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_t[4] = {0.0f};
    int _p_ldt = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slahb_(
        &_p_n,
        &_p_nb,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_t,
        &_p_ldt,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slahb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahb_basic();
    print_test_summary("slahb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
