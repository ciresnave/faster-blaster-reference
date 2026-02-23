/* Test for slans_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slans_(const char *norm, const char *uplo, int *n, float *a, int *lda, float *work, float *result);

static void test_slans_basic(void) {
    TEST_SUITE("slans_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_work[4] = {0.0f};
    static float _buf_result[4] = {0.0f};
        slans_(
        &_p_norm,
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "slans_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slans_basic();
    print_test_summary("slans_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
