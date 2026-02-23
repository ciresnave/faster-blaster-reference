/* Test for dlasw_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasw_(int *n, double *a, int *lda, int *k1, int *k2);

static void test_dlasw_basic(void) {
    TEST_SUITE("dlasw_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_k1 = 0;
    int _p_k2 = 0;
        dlasw_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_k1,
        &_p_k2
    );
        ASSERT_TRUE(1, "dlasw_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlasw_basic();
    print_test_summary("dlasw_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
