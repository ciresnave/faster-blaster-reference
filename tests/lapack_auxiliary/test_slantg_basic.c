/* Test for slantg_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slantg_(int *n, float *d, int *offd, float *x, int *lda, float *g, float *tol, float *work);

static void test_slantg_basic(void) {
    TEST_SUITE("slantg_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    int _p_offd = 0;
    static float _buf_x[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_g[4] = {0.0f};
    static float _buf_tol[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
        slantg_(
        &_p_n,
        _buf_d,
        &_p_offd,
        _buf_x,
        &_p_lda,
        _buf_g,
        _buf_tol,
        _buf_work
    );
        ASSERT_TRUE(1, "slantg_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slantg_basic();
    print_test_summary("slantg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
