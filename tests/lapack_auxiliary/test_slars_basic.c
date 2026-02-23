/* Test for slars_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slars_(char *side, int *pivot, int *direct, int *m, int *n, int *k, float *a, int *lda, int *ipiv, float *work);

static void test_slars_basic(void) {
    TEST_SUITE("slars_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_pivot = 0;
    int _p_direct = 0;
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_ipiv = 0;
    static float _buf_work[4] = {0.0f};
        slars_(
        &_p_side,
        &_p_pivot,
        &_p_direct,
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        &_p_ipiv,
        _buf_work
    );
        ASSERT_TRUE(1, "slars_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slars_basic();
    print_test_summary("slars_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
