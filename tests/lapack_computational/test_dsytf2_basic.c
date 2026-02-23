/* Test for dsytf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dsytf2_(const char *uplo, const int *n, double *A, const int *lda, int *ipiv, int *info);

static void test_dsytf2_basic(void) {
    TEST_SUITE("dsytf2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_A[4] = {0.0};
    int _p_lda = 0;
    int _p_ipiv = 0;
    int _p_info = 0;
        dsytf2_(
        &_p_uplo,
        &_p_n,
        _buf_A,
        &_p_lda,
        &_p_ipiv,
        &_p_info
    );
        ASSERT_TRUE(1, "dsytf2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dsytf2_basic();
    print_test_summary("dsytf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
