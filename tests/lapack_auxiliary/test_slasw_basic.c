/* Test for slasw_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasw_(int *n, float *a, int *lda, int *k1, int *k2);

static void test_slasw_basic(void) {
    TEST_SUITE("slasw_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_k1 = 0;
    int _p_k2 = 0;
        slasw_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_k1,
        &_p_k2
    );
        ASSERT_TRUE(1, "slasw_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasw_basic();
    print_test_summary("slasw_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
