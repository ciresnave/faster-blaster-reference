/* Test for slarfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float *v, int *ldv, float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);

static void test_slarfb_basic(void) {
    TEST_SUITE("slarfb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_trans = 'N';
    char _p_direct = 'N';
    char _p_storev = 'N';
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    static float _buf_t[4] = {0.0f};
    int _p_ldt = 0;
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    static float _buf_work[4] = {0.0f};
    int _p_ldwork = 0;
        slarfb_(
        &_p_side,
        &_p_trans,
        &_p_direct,
        &_p_storev,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_v,
        &_p_ldv,
        _buf_t,
        &_p_ldt,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_ldwork
    );
        ASSERT_TRUE(1, "slarfb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarfb_basic();
    print_test_summary("slarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
