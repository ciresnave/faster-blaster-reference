/* Test for dlactx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlactx_(int *n, double *a, int *lda, double *d, double *b, int *ldb, int *info);

static void test_dlactx_basic(void) {
    TEST_SUITE("dlactx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    int _p_info = 0;
        dlactx_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_d,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "dlactx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlactx_basic();
    print_test_summary("dlactx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
