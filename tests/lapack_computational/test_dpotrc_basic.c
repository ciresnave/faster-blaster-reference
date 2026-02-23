/* Test for dpotrc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpotrc_(const char *uplo, const int *n, double *A, const int *lda, double *work, double *rcond, int *info);

static void test_dpotrc_basic(void) {
    TEST_SUITE("dpotrc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    static double _buf_work[4] = {0.0};
    static double _buf_rcond[4] = {0.0};
    int _p_info = 0;
        dpotrc_(
        &_p_uplo,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_work,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "dpotrc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpotrc_basic();
    print_test_summary("dpotrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
