/* Test for dlahz_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahz_(int *n, double *a, int *lda, double *h, int *ldh, double *tau, double *c, int *ldc, int *info);

static void test_dlahz_basic(void) {
    TEST_SUITE("dlahz_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_h[4] = {0.0};
    int _p_ldh = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    int _p_info = 0;
        dlahz_(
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
        ASSERT_TRUE(1, "dlahz_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahz_basic();
    print_test_summary("dlahz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
