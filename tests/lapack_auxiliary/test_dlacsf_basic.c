/* Test for dlacsf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlacsf_(int *n, double *d, double *s, int *info);

static void test_dlacsf_basic(void) {
    TEST_SUITE("dlacsf_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_s[4] = {0.0};
    int _p_info = 0;
        dlacsf_(
        &_p_n,
        _buf_d,
        _buf_s,
        &_p_info
    );
        ASSERT_TRUE(1, "dlacsf_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlacsf_basic();
    print_test_summary("dlacsf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
