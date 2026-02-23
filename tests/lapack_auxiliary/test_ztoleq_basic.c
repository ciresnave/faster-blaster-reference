/* Test for ztoleq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ztoleq_(double *a_re, double *a_im, double *b_re, double *b_im, double *eps, int *result);

static void test_ztoleq_basic(void) {
    TEST_SUITE("ztoleq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a_re[4] = {0.0};
    static double _buf_a_im[4] = {0.0};
    static double _buf_b_re[4] = {0.0};
    static double _buf_b_im[4] = {0.0};
    static double _buf_eps[4] = {0.0};
    int _p_result = 0;
        ztoleq_(
        _buf_a_re,
        _buf_a_im,
        _buf_b_re,
        _buf_b_im,
        _buf_eps,
        &_p_result
    );
        ASSERT_TRUE(1, "ztoleq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ztoleq_basic();
    print_test_summary("ztoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
