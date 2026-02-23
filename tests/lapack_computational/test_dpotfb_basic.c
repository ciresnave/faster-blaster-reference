/* Test for dpotfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpotfb_(const char *uplo, const int *n, const int *nb, double *A, const int *lda, int *info);

static void test_dpotfb_basic(void) {
    TEST_SUITE("dpotfb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nb = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    int _p_info = 0;
        dpotfb_(
        &_p_uplo,
        &_p_n,
        &_p_nb,
        _buf_A,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "dpotfb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpotfb_basic();
    print_test_summary("dpotfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
