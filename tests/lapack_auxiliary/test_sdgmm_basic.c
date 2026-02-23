/* Test for sdgmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sdgmm_(char *side, int *m, int *n, float *a, int *lda, float *x, int *incx, float *b, int *ldb, int *info);

static void test_sdgmm_basic(void) {
    TEST_SUITE("sdgmm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_x[4] = {0.0f};
    int _p_incx = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        sdgmm_(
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
        ASSERT_TRUE(1, "sdgmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sdgmm_basic();
    print_test_summary("sdgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
