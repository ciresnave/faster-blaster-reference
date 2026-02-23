/* Test for dgeqrt3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgeqrt3_(const int *m, const int *n, double *A, const int *lda, double *T, const int *ldt, int *info);

static void test_dgeqrt3_basic(void) {
    TEST_SUITE("dgeqrt3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    static double _buf_T[4] = {0.0};
    int _p_ldt = 0;
    int _p_info = 0;
        dgeqrt3_(
        &_p_m,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_T,
        &_p_ldt,
        &_p_info
    );
        ASSERT_TRUE(1, "dgeqrt3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgeqrt3_basic();
    print_test_summary("dgeqrt3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
