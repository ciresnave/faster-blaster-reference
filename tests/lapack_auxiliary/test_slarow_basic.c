/* Test for slarow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarow_(int *m, float *a, int *lda, int *j1, float *f, float *c, float *s);

static void test_slarow_basic(void) {
    TEST_SUITE("slarow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_j1 = 0;
    static float _buf_f[4] = {0.0f};
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarow_(
        &_p_m,
        _buf_a,
        &_p_lda,
        &_p_j1,
        _buf_f,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarow_basic();
    print_test_summary("slarow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
