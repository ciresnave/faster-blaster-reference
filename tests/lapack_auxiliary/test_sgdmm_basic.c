/* Test for sgdmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgdmm_(int *m, int *n, float *d, float *a, int *lda, float *result, int *ldresult, int *info);

static void test_sgdmm_basic(void) {
    TEST_SUITE("sgdmm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_result[4] = {0.0f};
    int _p_ldresult = 0;
    int _p_info = 0;
        sgdmm_(
        &_p_m,
        &_p_n,
        _buf_d,
        _buf_a,
        &_p_lda,
        _buf_result,
        &_p_ldresult,
        &_p_info
    );
        ASSERT_TRUE(1, "sgdmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgdmm_basic();
    print_test_summary("sgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
