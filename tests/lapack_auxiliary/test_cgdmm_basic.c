/* Test for cgdmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgdmm_(char *side, int *m, int *n, float *d, float *a, int *lda, float *b, int *ldb);

static void test_cgdmm_basic(void) {
    TEST_SUITE("cgdmm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
        cgdmm_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_d,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb
    );
        ASSERT_TRUE(1, "cgdmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgdmm_basic();
    print_test_summary("cgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
