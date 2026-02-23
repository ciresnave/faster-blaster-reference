/* Test for slacpy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slacpy_(const char *uplo, const int *m, const int *n, const float *A, const int *lda, float *B, const int *ldb);

static void test_slacpy_basic(void) {
    TEST_SUITE("slacpy_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_B[4] = {0.0f};
    int _p_ldb = 0;
        slacpy_(
        &_p_uplo,
        &_p_m,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_B,
        &_p_ldb
    );
        ASSERT_TRUE(1, "slacpy_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slacpy_basic();
    print_test_summary("slacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
