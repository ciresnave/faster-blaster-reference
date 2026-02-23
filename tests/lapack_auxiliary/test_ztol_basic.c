/* Test for ztol_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ztol_(double *a_re, double *a_im, double *eps, double *tol);

static void test_ztol_basic(void) {
    TEST_SUITE("ztol_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a_re[4] = {0.0};
    static double _buf_a_im[4] = {0.0};
    static double _buf_eps[4] = {0.0};
    static double _buf_tol[4] = {0.0};
        ztol_(
        _buf_a_re,
        _buf_a_im,
        _buf_eps,
        _buf_tol
    );
        ASSERT_TRUE(1, "ztol_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ztol_basic();
    print_test_summary("ztol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
