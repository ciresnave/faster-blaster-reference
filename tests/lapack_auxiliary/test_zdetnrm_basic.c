/* Test for zdetnrm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zdetnrm_(int *n, double *a, int *lda, double *det);

static void test_zdetnrm_basic(void) {
    TEST_SUITE("zdetnrm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_det[4] = {0.0};
        zdetnrm_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_det
    );
        ASSERT_TRUE(1, "zdetnrm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zdetnrm_basic();
    print_test_summary("zdetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
