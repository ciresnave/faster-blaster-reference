/* Test for slarll_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarll_(int *n, float *c, float *s, float *a, int *lda);

static void test_slarll_basic(void) {
    TEST_SUITE("slarll_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
        slarll_(
        &_p_n,
        _buf_c,
        _buf_s,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "slarll_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarll_basic();
    print_test_summary("slarll_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
