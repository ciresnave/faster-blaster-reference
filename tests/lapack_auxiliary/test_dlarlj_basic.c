/* Test for dlarlj_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarlj_(int *n, double *a, int *lda, int *firstc, int *lastc, double *tau, double *c, double *s);

static void test_dlarlj_basic(void) {
    TEST_SUITE("dlarlj_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_firstc = 0;
    int _p_lastc = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlarlj_(
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_firstc,
        &_p_lastc,
        _buf_tau,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlarlj_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarlj_basic();
    print_test_summary("dlarlj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
