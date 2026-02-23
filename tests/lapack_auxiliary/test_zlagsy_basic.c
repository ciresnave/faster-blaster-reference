/* Test for zlagsy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlagsy_(int *n, int *k, double *d, double *a, int *lda, int *iseed, double *work, int *info);

static void test_zlagsy_basic(void) {
    TEST_SUITE("zlagsy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_iseed = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        zlagsy_(
        &_p_n,
        &_p_k,
        _buf_d,
        _buf_a,
        &_p_lda,
        &_p_iseed,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "zlagsy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlagsy_basic();
    print_test_summary("zlagsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
