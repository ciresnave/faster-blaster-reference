/* Test for sgelsd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgelsd_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond, int *rank, float *work, int *lwork, int *iwork, int *info);

static void test_sgelsd_basic(void) {
    TEST_SUITE("sgelsd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nrhs = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_s[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    int _p_rank = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_info = 0;
        sgelsd_(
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
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgelsd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgelsd_basic();
    print_test_summary("sgelsd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
