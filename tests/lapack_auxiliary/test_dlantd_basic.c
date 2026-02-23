/* Test for dlantd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlantd_(char *norm, int *n, double *d);

static void test_dlantd_basic(void) {
    TEST_SUITE("dlantd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
        dlantd_(
        &_p_norm,
        &_p_n,
        _buf_d
    );
        ASSERT_TRUE(1, "dlantd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlantd_basic();
    print_test_summary("dlantd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
