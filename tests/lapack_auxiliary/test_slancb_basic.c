/* Test for slancb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slancb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);

static void test_slancb_basic(void) {
    TEST_SUITE("slancb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    int _p_kl = 0;
    int _p_ku = 0;
    static float _buf_ab[4] = {0.0f};
    int _p_ldab = 0;
    static float _buf_work[4] = {0.0f};
        slancb_(
        &_p_norm,
        &_p_n,
        &_p_kl,
        &_p_ku,
        _buf_ab,
        &_p_ldab,
        _buf_work
    );
        ASSERT_TRUE(1, "slancb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slancb_basic();
    print_test_summary("slancb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
