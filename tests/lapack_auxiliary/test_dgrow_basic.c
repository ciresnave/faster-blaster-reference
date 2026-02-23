/* Test for dgrow_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgrow_(int *n, double *a, int *lda, double *afb, int *ldafb, int *ipiv, double *grow);

static void test_dgrow_basic(void) {
    TEST_SUITE("dgrow_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_afb[4] = {0.0};
    int _p_ldafb = 0;
    int _p_ipiv = 0;
    static double _buf_grow[4] = {0.0};
        dgrow_(
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_afb,
        &_p_ldafb,
        &_p_ipiv,
        _buf_grow
    );
        ASSERT_TRUE(1, "dgrow_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dgrow_basic();
    print_test_summary("dgrow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
