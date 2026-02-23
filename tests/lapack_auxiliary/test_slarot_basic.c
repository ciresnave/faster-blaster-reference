/* Test for slarot_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarot_(int *lplr, int *lpmtr, int *nrot, int *lda, float *a, int *xl, int *xr, float *c, float *s);

static void test_slarot_basic(void) {
    TEST_SUITE("slarot_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_lplr = 0;
    int _p_lpmtr = 0;
    int _p_nrot = 0;
    int _p_lda = 0;
    static float _buf_a[4] = {0.0f};
    int _p_xl = 0;
    int _p_xr = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slarot_(
        &_p_lplr,
        &_p_lpmtr,
        &_p_nrot,
        &_p_lda,
        _buf_a,
        &_p_xl,
        &_p_xr,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slarot_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarot_basic();
    print_test_summary("slarot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
