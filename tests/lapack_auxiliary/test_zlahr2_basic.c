/* Test for zlahr2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlahr2_(int *m, int *n, int *nb, double *a, int *lda, double *tau, double *t, int *ldt, double *y, int *ldy);

static void test_zlahr2_basic(void) {
    TEST_SUITE("zlahr2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nb = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_t[4] = {0.0};
    int _p_ldt = 0;
    static double _buf_y[4] = {0.0};
    int _p_ldy = 0;
        zlahr2_(
        &_p_m,
        &_p_n,
        &_p_nb,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_t,
        &_p_ldt,
        _buf_y,
        &_p_ldy
    );
        ASSERT_TRUE(1, "zlahr2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlahr2_basic();
    print_test_summary("zlahr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
