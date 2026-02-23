/* Test for dlayri_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlayri_(int *m, int *n, int *k, double *a, int *lda);

static void test_dlayri_basic(void) {
    TEST_SUITE("dlayri_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dlayri_(
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dlayri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlayri_basic();
    print_test_summary("dlayri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
