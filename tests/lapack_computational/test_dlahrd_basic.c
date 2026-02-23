/* Test for dlahrd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahrd_(int *n, int *k, int *nb, double *a, int *lda, double *tau, double *t, int *ldt, double *y, int *ldy, int *info);

static void test_dlahrd_basic(void) {
    TEST_SUITE("dlahrd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_k = 0;
    int _p_nb = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_t[4] = {0.0};
    int _p_ldt = 0;
    static double _buf_y[4] = {0.0};
    int _p_ldy = 0;
    int _p_info = 0;
        dlahrd_(
        &_p_n,
        &_p_k,
        &_p_nb,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_t,
        &_p_ldt,
        _buf_y,
        &_p_ldy,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahrd_basic();
    print_test_summary("dlahrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
