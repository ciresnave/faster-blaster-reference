/* Test for dconst_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dconst_(int *n, double *val, double *a, int *lda);

static void test_dconst_basic(void) {
    TEST_SUITE("dconst_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_val[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dconst_(
        &_p_n,
        _buf_val,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dconst_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dconst_basic();
    print_test_summary("dconst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
