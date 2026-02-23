/* Test for dlaks2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaks2_(int *n, double *a, int *lda, double *b, double *shift);

static void test_dlaks2_basic(void) {
    TEST_SUITE("dlaks2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    static double _buf_shift[4] = {0.0};
        dlaks2_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        _buf_shift
    );
        ASSERT_TRUE(1, "dlaks2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaks2_basic();
    print_test_summary("dlaks2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
