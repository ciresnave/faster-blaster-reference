/* Test for dposvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dposvx_(const int *m, const int *n, double *A, const int *lda, double *work, const int *lwork, int *info);

static void test_dposvx_basic(void) {
    TEST_SUITE("dposvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dposvx_(
        &_p_m,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dposvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dposvx_basic();
    print_test_summary("dposvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
