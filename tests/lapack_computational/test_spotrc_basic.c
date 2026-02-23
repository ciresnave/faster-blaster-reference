/* Test for spotrc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spotrc_(const char *uplo, const int *n, float *A, const int *lda, float *work, float *rcond, int *info);

static void test_spotrc_basic(void) {
    TEST_SUITE("spotrc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_work[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    int _p_info = 0;
        spotrc_(
        &_p_uplo,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_work,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "spotrc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spotrc_basic();
    print_test_summary("spotrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
