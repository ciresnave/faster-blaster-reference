/* Test for dlarow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarow_(int *m, double *a, int *lda, int *j1, double *f, double *c, double *s);

static void test_dlarow_basic(void) {
    TEST_SUITE("dlarow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_j1 = 0;
    static double _buf_f[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlarow_(
        &_p_m,
        _buf_a,
        &_p_lda,
        &_p_j1,
        _buf_f,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlarow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarow_basic();
    print_test_summary("dlarow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
