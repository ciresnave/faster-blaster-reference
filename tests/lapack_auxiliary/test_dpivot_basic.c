/* Test for dpivot_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpivot_(int *n, double *a, int *lda, int *ipiv);

static void test_dpivot_basic(void) {
    TEST_SUITE("dpivot_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_ipiv = 0;
        dpivot_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_ipiv
    );
        ASSERT_TRUE(1, "dpivot_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpivot_basic();
    print_test_summary("dpivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
