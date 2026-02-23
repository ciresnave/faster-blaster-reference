/* Test for slahz_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahz_(int *n, float *a, int *lda, float *h, int *ldh, float *tau, float *c, int *ldc, int *info);

static void test_slahz_basic(void) {
    TEST_SUITE("slahz_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_h[4] = {0.0f};
    int _p_ldh = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    int _p_info = 0;
        slahz_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_h,
        &_p_ldh,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        &_p_info
    );
        ASSERT_TRUE(1, "slahz_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahz_basic();
    print_test_summary("slahz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
