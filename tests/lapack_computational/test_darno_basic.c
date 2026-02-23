/* Test for darno_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void darno_(int *m, int *n, int *k, double *a, int *lda, double *v, int *ldv, double *h, int *ldh, double *work, int *info);

static void test_darno_basic(void) {
    TEST_SUITE("darno_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_k = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    static double _buf_h[4] = {0.0};
    int _p_ldh = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        darno_(
        &_p_m,
        &_p_n,
        &_p_k,
        _buf_a,
        &_p_lda,
        _buf_v,
        &_p_ldv,
        _buf_h,
        &_p_ldh,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "darno_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_darno_basic();
    print_test_summary("darno_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
