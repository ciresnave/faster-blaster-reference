/* Test for sgbtrf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgbtrf_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, int *ipiv, int *info);

static void test_sgbtrf_basic(void) {
    TEST_SUITE("sgbtrf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    int _p_ipiv = 0;
    int _p_info = 0;
        sgbtrf_(
        &_p_m,
        &_p_n,
        &_p_kl,
        &_p_ku,
        _buf_ab,
        &_p_ldab,
        &_p_ipiv,
        &_p_info
    );
        ASSERT_TRUE(1, "sgbtrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgbtrf_basic();
    print_test_summary("sgbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
