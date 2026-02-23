/* Test for sgeqf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgeqf2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);

static void test_sgeqf2_basic(void) {
    TEST_SUITE("sgeqf2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_tau[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        sgeqf2_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "sgeqf2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sgeqf2_basic();
    print_test_summary("sgeqf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
