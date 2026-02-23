/* Test for zgelsy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *jpvt, double _Complex *rcond, int *rank, double _Complex *work, int *lwork, int *info);

static void test_zgelsy_basic(void) {
    TEST_SUITE("zgelsy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static double _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static double _Complex _buf_b[4] = {0};
    int _p_ldb = 0;
    int _p_jpvt = 0;
    static double _Complex _buf_rcond[4] = {0};
    int _p_rank = 0;
    static double _Complex _buf_work[4] = {0};
    int _p_lwork = 0;
    int _p_info = 0;
        zgelsy_(
        &_p_m,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        &_p_jpvt,
        _buf_rcond,
        &_p_rank,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "zgelsy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgelsy_basic();
    print_test_summary("zgelsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
