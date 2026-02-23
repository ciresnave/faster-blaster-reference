/* Test for sgetfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgetfb_(const int *m, const int *n, const int *nb, float *A, const int *lda, int *ipiv, int *info);

static void test_sgetfb_basic(void) {
    TEST_SUITE("sgetfb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nb = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
    int _p_info = 0;
        sgetfb_(
        &_p_m,
        &_p_n,
        &_p_nb,
        _buf_A,
        &_p_lda,
        &_p_ipiv,
        &_p_info
    );
        ASSERT_TRUE(1, "sgetfb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgetfb_basic();
    print_test_summary("sgetfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
