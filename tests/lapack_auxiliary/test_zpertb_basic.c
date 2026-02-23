/* Test for zpertb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zpertb_(const int *m, const int *n, double *a, const int *lda, const double *pert);

static void test_zpertb_basic(void) {
    TEST_SUITE("zpertb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_pert[4] = {0.0};
        zpertb_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_pert
    );
        ASSERT_TRUE(1, "zpertb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zpertb_basic();
    print_test_summary("zpertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
