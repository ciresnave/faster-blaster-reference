/* Test for slart_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slart_(int *m, int *n, float *c, float *s, float *a, int *lda);

static void test_slart_basic(void) {
    TEST_SUITE("slart_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
        slart_(
        &_p_m,
        &_p_n,
        _buf_c,
        _buf_s,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "slart_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slart_basic();
    print_test_summary("slart_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
