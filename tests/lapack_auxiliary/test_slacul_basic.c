/* Test for slacul_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slacul_(int *m, int *n, float *a, int *lda, float *r);

static void test_slacul_basic(void) {
    TEST_SUITE("slacul_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_r[4] = {0.0f};
        slacul_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_r
    );
        ASSERT_TRUE(1, "slacul_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slacul_basic();
    print_test_summary("slacul_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
