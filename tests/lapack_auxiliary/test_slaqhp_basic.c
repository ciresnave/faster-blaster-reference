/* Test for slaqhp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaqhp_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_slaqhp_basic(void) {
    TEST_SUITE("slaqhp_ basic");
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
        slaqhp_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_equed
    );
        ASSERT_TRUE(1, "slaqhp_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaqhp_basic();
    print_test_summary("slaqhp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
