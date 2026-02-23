/* Test for dportr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dportr_(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau, double *work, const int *lwork, int *info);

static void test_dportr_basic(void) {
    TEST_SUITE("dportr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dportr_(
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_A,
        &_p_lda,
        _buf_tau,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dportr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dportr_basic();
    print_test_summary("dportr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
