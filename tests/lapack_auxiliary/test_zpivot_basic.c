/* Test for zpivot_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zpivot_(const int *n, double *a, const int *lda, const int *ipiv);

static void test_zpivot_basic(void) {
    TEST_SUITE("zpivot_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_ipiv = 0;
        zpivot_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_ipiv
    );
        ASSERT_TRUE(1, "zpivot_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zpivot_basic();
    print_test_summary("zpivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
