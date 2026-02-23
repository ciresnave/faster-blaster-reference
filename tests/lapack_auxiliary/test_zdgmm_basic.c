/* Test for zdgmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zdgmm_(char *side, int *m, int *n, double *a, int *lda, double *x, int *incx, double *b, int *ldb);

static void test_zdgmm_basic(void) {
    TEST_SUITE("zdgmm_ basic");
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
        zdgmm_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_x,
        &_p_incx,
        _buf_b,
        &_p_ldb
    );
        ASSERT_TRUE(1, "zdgmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zdgmm_basic();
    print_test_summary("zdgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
