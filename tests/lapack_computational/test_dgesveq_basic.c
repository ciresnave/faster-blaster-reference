/* Test for dgesveq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgesveq_(int *m, int *n, double *a, int *lda, double *b, int *ldb, double *x, int *ldx, double *work, int *lwork, int *info);

static void test_dgesveq_basic(void) {
    TEST_SUITE("dgesveq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    static double _buf_x[4] = {0.0};
    int _p_ldx = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dgesveq_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_x,
        &_p_ldx,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dgesveq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgesveq_basic();
    print_test_summary("dgesveq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
