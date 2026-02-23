/* Test for slanb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slanb_(const char *norm, int *n, int *k, float *ab, int *ldab, float *work, float *result);

static void test_slanb_basic(void) {
    TEST_SUITE("slanb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_work[4] = {0.0f};
    static float _buf_result[4] = {0.0f};
        slanb_(
        &_p_norm,
        &_p_n,
        &_p_k,
        _buf_ab,
        &_p_ldab,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "slanb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slanb_basic();
    print_test_summary("slanb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
