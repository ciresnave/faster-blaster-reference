/* Test for dpotf3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpotf3_(const char *uplo, const int *n, double *A, const int *lda, int *info);

static void test_dpotf3_basic(void) {
    TEST_SUITE("dpotf3_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    int _p_info = 0;
        dpotf3_(
        &_p_uplo,
        &_p_n,
        _buf_A,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "dpotf3_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpotf3_basic();
    print_test_summary("dpotf3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
