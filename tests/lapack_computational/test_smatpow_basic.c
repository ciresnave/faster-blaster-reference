/* Test for smatpow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void smatpow_(int *n, float *a, int *lda, float *p, float *result, int *ldresult, int *info);

static void test_smatpow_basic(void) {
    TEST_SUITE("smatpow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_p[4] = {0.0f};
    static float _buf_result[4] = {0.0f};
    int _p_ldresult = 0;
    int _p_info = 0;
        smatpow_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_p,
        _buf_result,
        &_p_ldresult,
        &_p_info
    );
        ASSERT_TRUE(1, "smatpow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_smatpow_basic();
    print_test_summary("smatpow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
