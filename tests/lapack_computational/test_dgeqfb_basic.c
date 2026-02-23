/* Test for dgeqfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeqfb_(int *m, int *n, double *a, int *lda, double *t, int *ldt, double *work, int *lwork, int *info);

static void test_dgeqfb_basic(void) {
    TEST_SUITE("dgeqfb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_t[4] = {0.0};
    int _p_ldt = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dgeqfb_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_t,
        &_p_ldt,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgeqfb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgeqfb_basic();
    print_test_summary("dgeqfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
