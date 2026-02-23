/* Test for slaks2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaks2_(int *n, float *a, int *lda, float *b, float *shift);

static void test_slaks2_basic(void) {
    TEST_SUITE("slaks2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    static float _buf_shift[4] = {0.0f};
        slaks2_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        _buf_shift
    );
        ASSERT_TRUE(1, "slaks2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaks2_basic();
    print_test_summary("slaks2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
