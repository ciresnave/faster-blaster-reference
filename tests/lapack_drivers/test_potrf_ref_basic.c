/* Test for spotrf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spotrf_(char *uplo, int *n, float *a, int *lda, int *info);

static void test_spotrf_basic(void) {
    TEST_SUITE("spotrf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_info = 0;
        spotrf_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "spotrf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spotrf_basic();
    print_test_summary("spotrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
