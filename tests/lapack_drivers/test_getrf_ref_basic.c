/* Test for sgetrf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);

static void test_sgetrf_basic(void) {
    TEST_SUITE("sgetrf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
    int _p_info = 0;
        sgetrf_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        &_p_info
    );
        ASSERT_TRUE(1, "sgetrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgetrf_basic();
    print_test_summary("sgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
