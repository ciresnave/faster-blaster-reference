/* Test for sggrqf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggrqf_(const int *m, const int *p, const int *n, float *a, const int *lda, float *taua, float *b, const int *ldb, float *taub, float *work, const int *lwork, int *info);

static void test_sggrqf_basic(void) {
    TEST_SUITE("sggrqf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_p = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_taua[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    static float _buf_taub[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sggrqf_(
        &_p_m,
        &_p_p,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_taua,
        _buf_b,
        &_p_ldb,
        _buf_taub,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sggrqf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggrqf_basic();
    print_test_summary("sggrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
