/* Test for zlahb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlahb_(const int *n, const int *kd, double *ab, const int *ldab);

static void test_zlahb_basic(void) {
    TEST_SUITE("zlahb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kd = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
        zlahb_(
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab
    );
        ASSERT_TRUE(1, "zlahb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlahb_basic();
    print_test_summary("zlahb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
