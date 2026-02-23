/* Test for dlakn_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlakn_(int *n, double *d, double *e, double *e2, double *kn);

static void test_dlakn_basic(void) {
    TEST_SUITE("dlakn_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_e2[4] = {0.0};
    static double _buf_kn[4] = {0.0};
        dlakn_(
        &_p_n,
        _buf_d,
        _buf_e,
        _buf_e2,
        _buf_kn
    );
        ASSERT_TRUE(1, "dlakn_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlakn_basic();
    print_test_summary("dlakn_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
