/* Test for slarts_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarts_(int *m, int *n, int *ks, float *d, float *e, float *a, int *lda, float *c, float *s);

static void test_slarts_basic(void) {
    TEST_SUITE("slarts_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    int _p_ks = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarts_(
        &_p_m,
        &_p_n,
        &_p_ks,
        _buf_d,
        _buf_e,
        _buf_a,
        &_p_lda,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarts_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarts_basic();
    print_test_summary("slarts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
