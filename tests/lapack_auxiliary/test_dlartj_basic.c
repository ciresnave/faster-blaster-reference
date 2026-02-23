/* Test for dlartj_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlartj_(double *c, double *s, double *c_inv, double *s_inv);

static void test_dlartj_basic(void) {
    TEST_SUITE("dlartj_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
    static double _buf_c_inv[4] = {0.0};
    static double _buf_s_inv[4] = {0.0};
        dlartj_(
        _buf_c,
        _buf_s,
        _buf_c_inv,
        _buf_s_inv
    );
        ASSERT_TRUE(1, "dlartj_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlartj_basic();
    print_test_summary("dlartj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
