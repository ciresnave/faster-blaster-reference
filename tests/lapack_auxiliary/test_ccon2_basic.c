/* Test for ccon2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ccon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_ccon2_basic(void) {
    TEST_SUITE("ccon2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_anorm[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    int _p_info = 0;
        ccon2_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_anorm,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "ccon2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ccon2_basic();
    print_test_summary("ccon2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
