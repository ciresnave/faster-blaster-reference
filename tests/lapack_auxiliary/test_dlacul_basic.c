/* Test for dlacul_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlacul_(int *m, int *n, double *a, int *lda, double *r);

static void test_dlacul_basic(void) {
    TEST_SUITE("dlacul_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_r[4] = {0.0};
        dlacul_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_r
    );
        ASSERT_TRUE(1, "dlacul_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlacul_basic();
    print_test_summary("dlacul_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
