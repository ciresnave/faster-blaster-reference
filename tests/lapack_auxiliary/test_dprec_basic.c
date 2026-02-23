/* Test for dprec_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dprec_(double *anorm, double *bnorm, double *xnorm, double *prec);

static void test_dprec_basic(void) {
    TEST_SUITE("dprec_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_anorm[4] = {0.0};
    static double _buf_bnorm[4] = {0.0};
    static double _buf_xnorm[4] = {0.0};
    static double _buf_prec[4] = {0.0};
        dprec_(
        _buf_anorm,
        _buf_bnorm,
        _buf_xnorm,
        _buf_prec
    );
        ASSERT_TRUE(1, "dprec_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dprec_basic();
    print_test_summary("dprec_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
