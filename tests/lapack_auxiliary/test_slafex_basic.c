/* Test for slafex_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slafex_(int *n, float *a, int *lda, int *idx);

static void test_slafex_basic(void) {
    TEST_SUITE("slafex_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_idx = 0;
        slafex_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_idx
    );
        ASSERT_TRUE(1, "slafex_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slafex_basic();
    print_test_summary("slafex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
