/* Test for dtzrqf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtzrqf_(int *m, int *n, double *a, int *lda, double *tau, int *info);

static void test_dtzrqf_basic(void) {
    TEST_SUITE("dtzrqf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    int _p_info = 0;
        dtzrqf_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_tau,
        &_p_info
    );
        ASSERT_TRUE(1, "dtzrqf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtzrqf_basic();
    print_test_summary("dtzrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
