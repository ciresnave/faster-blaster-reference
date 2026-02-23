/* Test for zgrowf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgrowf_(int *m, int *n, double *a, int *lda, double *u, int *ldu, double *grow, int *info);

static void test_zgrowf_basic(void) {
    TEST_SUITE("zgrowf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_u[4] = {0.0};
    int _p_ldu = 0;
    static double _buf_grow[4] = {0.0};
    int _p_info = 0;
        zgrowf_(
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_u,
        &_p_ldu,
        _buf_grow,
        &_p_info
    );
        ASSERT_TRUE(1, "zgrowf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgrowf_basic();
    print_test_summary("zgrowf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
