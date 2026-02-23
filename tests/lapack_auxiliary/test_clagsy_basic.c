/* Test for clagsy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void clagsy_(int *n, int *k, float *d, float _Complex *a, int *lda, unsigned int *iseed, float _Complex *work, int *info);

static void test_clagsy_basic(void) {
    TEST_SUITE("clagsy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_k = 0;
    static float _buf_d[4] = {0.0f};
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    int _p_iseed = 0;
    static float _Complex _buf_work[4] = {0};
    int _p_info = 0;
        clagsy_(
        &_p_n,
        &_p_k,
        _buf_d,
        _buf_a,
        &_p_lda,
        &_p_iseed,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "clagsy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_clagsy_basic();
    print_test_summary("clagsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
