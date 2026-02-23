/* Test for slaswp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaswp_(const int *n, float *A, const int *lda, const int *k1, const int *k2, const int *ipiv, const int *incx);

static void test_slaswp_basic(void) {
    TEST_SUITE("slaswp_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    int _p_k1 = 0;
    int _p_k2 = 0;
    int _p_ipiv = 0;
    int _p_incx = 0;
        slaswp_(
        &_p_n,
        _buf_A,
        &_p_lda,
        &_p_k1,
        &_p_k2,
        &_p_ipiv,
        &_p_incx
    );
        ASSERT_TRUE(1, "slaswp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaswp_basic();
    print_test_summary("slaswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
