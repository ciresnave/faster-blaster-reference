/* Test for slarf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarf_(const char *side, const int *m, const int *n, const float *v, const int *incv, const float *tau, float *c, const int *ldc, float *work);

static void test_slarf_basic(void) {
    TEST_SUITE("slarf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_v[4] = {0.0f};
    int _p_incv = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    static float _buf_work[4] = {0.0f};
        slarf_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_v,
        &_p_incv,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work
    );
        ASSERT_TRUE(1, "slarf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarf_basic();
    print_test_summary("slarf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
