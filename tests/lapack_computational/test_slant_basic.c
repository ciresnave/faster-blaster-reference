/* Test for slant_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slant_(const char *norm, const char *uplo, const char *diag, int *n, float *a, int *lda, float *work, float *result);

static void test_slant_basic(void) {
    TEST_SUITE("slant_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    char _p_uplo = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_work[4] = {0.0f};
    static float _buf_result[4] = {0.0f};
        slant_(
        &_p_norm,
        &_p_uplo,
        &_p_diag,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "slant_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slant_basic();
    print_test_summary("slant_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
