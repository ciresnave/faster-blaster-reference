/* Test for dlara_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlara_(int *itype, int *n, double *a, int *lda, double *b, double *tau, double *c, double *vjp, double *work, double *rcond);

static void test_dlara_basic(void) {
    TEST_SUITE("dlara_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_itype = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_vjp[4] = {0.0};
    static double _buf_work[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
        dlara_(
        &_p_itype,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        _buf_tau,
        _buf_c,
        _buf_vjp,
        _buf_work,
        _buf_rcond
    );
        ASSERT_TRUE(1, "dlara_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlara_basic();
    print_test_summary("dlara_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
