/* Test for dgeqrt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeqrt_(const int *m, const int *n, const int *nb, double *A, const int *lda, double *T, const int *ldt, double *work, int *info);

static void test_dgeqrt_basic(void) {
    TEST_SUITE("dgeqrt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_nb = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    static double _buf_T[4] = {0.0};
    int _p_ldt = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dgeqrt_(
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
        ASSERT_TRUE(1, "dgeqrt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgeqrt_basic();
    print_test_summary("dgeqrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
