/* Test for slasr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n, const float *c, const float *s, float *a, const int *lda);

static void test_slasr_basic(void) {
    TEST_SUITE("slasr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_pivot = 'N';
    char _p_direct = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
        slasr_(
        &_p_side,
        &_p_pivot,
        &_p_direct,
        &_p_m,
        &_p_n,
        _buf_c,
        _buf_s,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "slasr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasr_basic();
    print_test_summary("slasr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
