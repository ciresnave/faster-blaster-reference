/* Test for slaqsy2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaqsy2_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_slaqsy2_basic(void) {
    TEST_SUITE("slaqsy2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_s[4] = {0.0f};
    static float _buf_scond[4] = {0.0f};
    static float _buf_amax[4] = {0.0f};
    char _p_equed = 'N';
        slaqsy2_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_equed
    );
        ASSERT_TRUE(1, "slaqsy2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaqsy2_basic();
    print_test_summary("slaqsy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
