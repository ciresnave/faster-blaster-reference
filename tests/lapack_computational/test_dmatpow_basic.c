/* Test for dmatpow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dmatpow_(int *n, double *a, int *lda, double *p, double *result, int *ldresult, int *info);

static void test_dmatpow_basic(void) {
    TEST_SUITE("dmatpow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_p[4] = {0.0};
    static double _buf_result[4] = {0.0};
    int _p_ldresult = 0;
    int _p_info = 0;
        dmatpow_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_p,
        _buf_result,
        &_p_ldresult,
        &_p_info
    );
        ASSERT_TRUE(1, "dmatpow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dmatpow_basic();
    print_test_summary("dmatpow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
