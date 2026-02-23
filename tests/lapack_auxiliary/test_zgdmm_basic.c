/* Test for zgdmm_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgdmm_(const char *side, const int *m, const int *n, const double *d, const double *a, const int *lda, double *b, const int *ldb);

static void test_zgdmm_basic(void) {
    TEST_SUITE("zgdmm_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
        zgdmm_(
        &_p_side,
        &_p_m,
        &_p_n,
        _buf_d,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb
    );
        ASSERT_TRUE(1, "zgdmm_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zgdmm_basic();
    print_test_summary("zgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
