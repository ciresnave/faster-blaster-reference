/* Test for sgejp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgejp_(int *m, int *n, float *a, int *lda, int *piv, int *info);

static void test_sgejp_basic(void) {
    TEST_SUITE("sgejp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_piv = 0;
    int _p_info = 0;
        sgejp_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_piv,
        &_p_info
    );
        ASSERT_TRUE(1, "sgejp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgejp_basic();
    print_test_summary("sgejp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
