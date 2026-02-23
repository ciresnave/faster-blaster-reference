/* Test for slaccl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaccl_(int *m, int *n, float *a, int *lda, float *c);

static void test_slaccl_basic(void) {
    TEST_SUITE("slaccl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_c[4] = {0.0f};
        slaccl_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_c
    );
        ASSERT_TRUE(1, "slaccl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaccl_basic();
    print_test_summary("slaccl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
