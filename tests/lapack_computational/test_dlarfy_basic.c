/* Test for dlarfy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarfy_(const char *uplo, int *n, double *v, int *incv, double *tau, double *c, int *ldc, double *work, int *info);

static void test_dlarfy_basic(void) {
    TEST_SUITE("dlarfy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_v[4] = {0.0};
    int _p_incv = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dlarfy_(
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
        ASSERT_TRUE(1, "dlarfy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarfy_basic();
    print_test_summary("dlarfy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
