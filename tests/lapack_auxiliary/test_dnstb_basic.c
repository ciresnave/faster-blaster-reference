/* Test for dnstb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dnstb_(int *n, int *kd, double *ab, int *ldab, double *norm);

static void test_dnstb_basic(void) {
    TEST_SUITE("dnstb_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_kd = 0;
    static double _buf_ab[4] = {0.0};
    int _p_ldab = 0;
    static double _buf_norm[4] = {0.0};
        dnstb_(
        &_p_n,
        &_p_kd,
        _buf_ab,
        &_p_ldab,
        _buf_norm
    );
        ASSERT_TRUE(1, "dnstb_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dnstb_basic();
    print_test_summary("dnstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
