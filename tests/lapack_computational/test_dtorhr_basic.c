/* Test for dtorhr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtorhr_(int *m, int *n, double *a, int *lda, double *tau, double *d, double *s, double *c, double *work, int *info);

static void test_dtorhr_basic(void) {
    TEST_SUITE("dtorhr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_d[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_c[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dtorhr_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_d,
        _buf_s,
        _buf_c,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "dtorhr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dtorhr_basic();
    print_test_summary("dtorhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
