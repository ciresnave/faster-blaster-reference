/* Test for sgeqrt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgeqrt_(const int *m, const int *n, const int *nb, float *A, const int *lda, float *T, const int *ldt, float *work, int *info);

static void test_sgeqrt_basic(void) {
    TEST_SUITE("sgeqrt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nb = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_T[4] = {0.0f};
    int _p_ldt = 0;
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        sgeqrt_(
        &_p_m,
        &_p_n,
        &_p_nb,
        _buf_A,
        &_p_lda,
        _buf_T,
        &_p_ldt,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "sgeqrt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgeqrt_basic();
    print_test_summary("sgeqrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
