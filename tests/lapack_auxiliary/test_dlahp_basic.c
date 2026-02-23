/* Test for dlahp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahp_(int *n, int *k, double *a, int *lda, double *tau, double *y, int *ldy, int *info);

static void test_dlahp_basic(void) {
    TEST_SUITE("dlahp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_y[4] = {0.0};
    int _p_ldy = 0;
    int _p_info = 0;
        dlahp_(
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_y,
        &_p_ldy,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahp_basic();
    print_test_summary("dlahp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
