/* Test for dlanth_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlanth_(char *norm, int *n, double *a, int *lda, double *work);

static void test_dlanth_basic(void) {
    TEST_SUITE("dlanth_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_work[4] = {0.0};
        dlanth_(
        &_p_norm,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work
    );
        ASSERT_TRUE(1, "dlanth_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlanth_basic();
    print_test_summary("dlanth_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
