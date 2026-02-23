/* Test for slarlj_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarlj_(int *n, float *a, int *lda, int *k1, int *k2, float *c, float *s);

static void test_slarlj_basic(void) {
    TEST_SUITE("slarlj_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_k1 = 0;
    int _p_k2 = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarlj_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_k1,
        &_p_k2,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarlj_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarlj_basic();
    print_test_summary("slarlj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
