/* Test for sorber_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sorber_(int *m, int *n, float *a, int *lda, float *b, float *x, float *itol, int *niter, float *residual, float *info);

static void test_sorber_basic(void) {
    TEST_SUITE("sorber_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    static float _buf_x[4] = {0.0f};
    static float _buf_itol[4] = {0.0f};
    int _p_niter = 0;
    static float _buf_residual[4] = {0.0f};
    static float _buf_info[4] = {0.0f};
        sorber_(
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
        ASSERT_TRUE(1, "sorber_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sorber_basic();
    print_test_summary("sorber_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
