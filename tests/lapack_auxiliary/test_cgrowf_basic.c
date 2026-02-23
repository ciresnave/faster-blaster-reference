/* Test for cgrowf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgrowf_(int *m, int *n, float *a, int *lda, float *u, int *ldu, float *grow, int *info);

static void test_cgrowf_basic(void) {
    TEST_SUITE("cgrowf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_u[4] = {0.0f};
    int _p_ldu = 0;
    static float _buf_grow[4] = {0.0f};
    int _p_info = 0;
        cgrowf_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_u,
        &_p_ldu,
        _buf_grow,
        &_p_info
    );
        ASSERT_TRUE(1, "cgrowf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cgrowf_basic();
    print_test_summary("cgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
