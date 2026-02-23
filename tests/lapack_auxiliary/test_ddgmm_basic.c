/* Test for ddgmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ddgmm_(char *side, int *m, int *n, double *a, int *lda, double *x, int *incx, double *b, int *ldb, int *info);

static void test_ddgmm_basic(void) {
    TEST_SUITE("ddgmm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_x[4] = {0.0};
    int _p_incx = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    int _p_info = 0;
        ddgmm_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_x,
        &_p_incx,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "ddgmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ddgmm_basic();
    print_test_summary("ddgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
