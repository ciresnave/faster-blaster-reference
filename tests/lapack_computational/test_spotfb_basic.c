/* Test for spotfb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spotfb_(const char *uplo, const int *n, const int *nb, float *A, const int *lda, int *info);

static void test_spotfb_basic(void) {
    TEST_SUITE("spotfb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    int _p_nb = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    int _p_info = 0;
        spotfb_(
        &_p_uplo,
        &_p_n,
        &_p_nb,
        _buf_A,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "spotfb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spotfb_basic();
    print_test_summary("spotfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
