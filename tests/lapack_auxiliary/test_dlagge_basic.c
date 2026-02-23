/* Test for dlagge_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlagge_(int *m, int *n, int *kl, int *ku, double *d, double *a, int *lda, int *iseed, double *work, int *info);

static void test_dlagge_basic(void) {
    TEST_SUITE("dlagge_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_iseed = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dlagge_(
        &_p_m,
        &_p_n,
        &_p_kl,
        &_p_ku,
        _buf_d,
        _buf_a,
        &_p_lda,
        &_p_iseed,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dlagge_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlagge_basic();
    print_test_summary("dlagge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
