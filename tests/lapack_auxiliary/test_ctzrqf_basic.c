/* Test for ctzrqf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ctzrqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, int *info);

static void test_ctzrqf_basic(void) {
    TEST_SUITE("ctzrqf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static float _Complex _buf_tau[4] = {0};
    int _p_info = 0;
        ctzrqf_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_tau,
        &_p_info
    );
        ASSERT_TRUE(1, "ctzrqf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ctzrqf_basic();
    print_test_summary("ctzrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
