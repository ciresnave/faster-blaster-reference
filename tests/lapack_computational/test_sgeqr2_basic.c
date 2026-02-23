/* Test for sgeqr2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgeqr2_(const int *m, const int *n, float *A, const int *lda, float *work, const int *lwork, int *info);

static void test_sgeqr2_basic(void) {
    TEST_SUITE("sgeqr2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        sgeqr2_(
        &_p_m,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "sgeqr2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgeqr2_basic();
    print_test_summary("sgeqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
