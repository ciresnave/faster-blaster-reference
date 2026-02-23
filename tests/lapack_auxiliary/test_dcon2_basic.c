/* Test for dcon2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dcon2_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);

static void test_dcon2_basic(void) {
    TEST_SUITE("dcon2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_anorm[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    int _p_info = 0;
        dcon2_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_anorm,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "dcon2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dcon2_basic();
    print_test_summary("dcon2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
