/* Test for scon2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void scon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_scon2_basic(void) {
    TEST_SUITE("scon2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_anorm[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    int _p_info = 0;
        scon2_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_anorm,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "scon2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_scon2_basic();
    print_test_summary("scon2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
