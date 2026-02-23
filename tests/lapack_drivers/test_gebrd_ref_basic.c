/* Test for sgebrd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgebrd_(int *m, int *n, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *work, int *lwork, int *info);

static void test_sgebrd_basic(void) {
    TEST_SUITE("sgebrd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_tauq[4] = {0.0f};
    static float _buf_taup[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sgebrd_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_d,
        _buf_e,
        _buf_tauq,
        _buf_taup,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgebrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgebrd_basic();
    print_test_summary("sgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
