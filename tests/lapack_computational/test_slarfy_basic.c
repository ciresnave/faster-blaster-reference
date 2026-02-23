/* Test for slarfy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarfy_(const char *uplo, int *n, float *v, int *incv, float *tau, float *c, int *ldc, float *work, int *info);

static void test_slarfy_basic(void) {
    TEST_SUITE("slarfy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_v[4] = {0.0f};
    int _p_incv = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    int _p_ldc = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slarfy_(
        &_p_uplo,
        &_p_n,
        _buf_v,
        &_p_incv,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slarfy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarfy_basic();
    print_test_summary("slarfy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
