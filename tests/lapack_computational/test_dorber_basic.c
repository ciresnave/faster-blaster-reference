/* Test for dorber_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dorber_(int *m, int *n, double *a, int *lda, double *b, double *x, double *itol, int *niter, double *residual, double *info);

static void test_dorber_basic(void) {
    TEST_SUITE("dorber_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    static double _buf_x[4] = {0.0};
    static double _buf_itol[4] = {0.0};
    int _p_niter = 0;
    static double _buf_residual[4] = {0.0};
    static double _buf_info[4] = {0.0};
        dorber_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        _buf_x,
        _buf_itol,
        &_p_niter,
        _buf_residual,
        _buf_info
    );
        ASSERT_TRUE(1, "dorber_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dorber_basic();
    print_test_summary("dorber_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
