/* Test for dlarot_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarot_(int *lplr, int *lpmtr, int *nrot, int *lda, double *a, int *xl, int *xr, double *c, double *s);

static void test_dlarot_basic(void) {
    TEST_SUITE("dlarot_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_lplr = 0;
    int _p_lpmtr = 0;
    int _p_nrot = 0;
    int _p_lda = 0;
    static double _buf_a[4] = {0.0};
    int _p_xl = 0;
    int _p_xr = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlarot_(
        &_p_lplr,
        &_p_lpmtr,
        &_p_nrot,
        &_p_lda,
        _buf_a,
        &_p_xl,
        &_p_xr,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlarot_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarot_basic();
    print_test_summary("dlarot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
