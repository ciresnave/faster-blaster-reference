/* Test for dlafex_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlafex_(int *n, double *a, int *lda, int *idx);

static void test_dlafex_basic(void) {
    TEST_SUITE("dlafex_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_idx = 0;
        dlafex_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_idx
    );
        ASSERT_TRUE(1, "dlafex_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlafex_basic();
    print_test_summary("dlafex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
