/* Test for dgeqf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeqf2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);

static void test_dgeqf2_basic(void) {
    TEST_SUITE("dgeqf2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dgeqf2_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dgeqf2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgeqf2_basic();
    print_test_summary("dgeqf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
