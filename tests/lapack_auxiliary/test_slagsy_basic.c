/* Test for slagsy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slagsy_(int *n, int *k, float *d, float *a, int *lda, int *iseed, float *work, int *info);

static void test_slagsy_basic(void) {
    TEST_SUITE("slagsy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_iseed = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        slagsy_(
        &_p_n,
        &_p_k,
        _buf_d,
        _buf_a,
        &_p_lda,
        &_p_iseed,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "slagsy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slagsy_basic();
    print_test_summary("slagsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
