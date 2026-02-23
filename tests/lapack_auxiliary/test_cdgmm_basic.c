/* Test for cdgmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cdgmm_(char *side, int *m, int *n, float _Complex *a, int *lda, float _Complex *x, int *incx, float _Complex *c, int *ldc);

static void test_cdgmm_basic(void) {
    TEST_SUITE("cdgmm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static float _Complex _buf_x[4] = {0};
    int _p_incx = 0;
    static float _Complex _buf_c[4] = {0};
    int _p_ldc = 0;
        cdgmm_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_x,
        &_p_incx,
        _buf_c,
        &_p_ldc
    );
        ASSERT_TRUE(1, "cdgmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cdgmm_basic();
    print_test_summary("cdgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
