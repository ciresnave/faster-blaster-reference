/* Test for sgrow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgrow_(int *n, float *a, int *lda, float *afb, int *ldafb, int *ipiv, float *grow);

static void test_sgrow_basic(void) {
    TEST_SUITE("sgrow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_afb[4] = {0.0f};
    int _p_ldafb = 0;
    int _p_ipiv = 0;
    static float _buf_grow[4] = {0.0f};
        sgrow_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_afb,
        &_p_ldafb,
        &_p_ipiv,
        _buf_grow
    );
        ASSERT_TRUE(1, "sgrow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgrow_basic();
    print_test_summary("sgrow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
