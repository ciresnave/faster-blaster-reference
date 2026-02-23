/* Test for dlantg_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlantg_(int *n, double *d, int *offd, double *x, int *lda, double *g, double *tol, double *work);

static void test_dlantg_basic(void) {
    TEST_SUITE("dlantg_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    int _p_offd = 0;
    static double _buf_x[4] = {0.0};
    int _p_lda = 0;
    static double _buf_g[4] = {0.0};
    static double _buf_tol[4] = {0.0};
    static double _buf_work[4] = {0.0};
        dlantg_(
        &_p_n,
        _buf_d,
        &_p_offd,
        _buf_x,
        &_p_lda,
        _buf_g,
        _buf_tol,
        _buf_work
    );
        ASSERT_TRUE(1, "dlantg_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlantg_basic();
    print_test_summary("dlantg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
