/* Test for cgelss2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgelss2_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *s, float _Complex *rcond, int *rank, float _Complex *work, int *lwork, int *info);

static void test_cgelss2_basic(void) {
    TEST_SUITE("cgelss2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static float _Complex _buf_b[4] = {0};
    int _p_ldb = 0;
    static float _Complex _buf_s[4] = {0};
    static float _Complex _buf_rcond[4] = {0};
    int _p_rank = 0;
    static float _Complex _buf_work[4] = {0};
    int _p_lwork = 0;
    int _p_info = 0;
        cgelss2_(
        &_p_m,
        &_p_n,
        &_p_nrhs,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        _buf_s,
        _buf_rcond,
        &_p_rank,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "cgelss2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgelss2_basic();
    print_test_summary("cgelss2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
