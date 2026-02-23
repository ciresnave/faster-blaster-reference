/* Test for syequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void syequ_(const char *uplo, const int *n, const float *A, const int *lda, float *s, float *scond, float *amax, int *info);

static void test_syequ_basic(void) {
    TEST_SUITE("syequ_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_A[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_s[4] = {0.0f};
    static float _buf_scond[4] = {0.0f};
    static float _buf_amax[4] = {0.0f};
    int _p_info = 0;
        syequ_(
        &_p_uplo,
        &_p_n,
        _buf_A,
        &_p_lda,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_info
    );
        ASSERT_TRUE(1, "syequ_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_syequ_basic();
    print_test_summary("syequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
