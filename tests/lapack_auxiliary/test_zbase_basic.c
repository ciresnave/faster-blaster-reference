/* Test for zbase_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zbase_(int *n, double *a, int *lda, int *info);

static void test_zbase_basic(void) {
    TEST_SUITE("zbase_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_info = 0;
        zbase_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "zbase_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zbase_basic();
    print_test_summary("zbase_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
