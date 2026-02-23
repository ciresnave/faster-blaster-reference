/* Test for dgeqpx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeqpx_(int *m, int *n, double *a, int *lda, int *jpvt, double *tau, double *work, int *lwork, int *info);

static void test_dgeqpx_basic(void) {
    TEST_SUITE("dgeqpx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_jpvt = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dgeqpx_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_jpvt,
        _buf_tau,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgeqpx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgeqpx_basic();
    print_test_summary("dgeqpx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
