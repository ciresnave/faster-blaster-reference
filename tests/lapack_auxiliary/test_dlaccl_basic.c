/* Test for dlaccl_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaccl_(int *m, int *n, double *a, int *lda, double *c);

static void test_dlaccl_basic(void) {
    TEST_SUITE("dlaccl_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_c[4] = {0.0};
        dlaccl_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_c
    );
        ASSERT_TRUE(1, "dlaccl_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaccl_basic();
    print_test_summary("dlaccl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
