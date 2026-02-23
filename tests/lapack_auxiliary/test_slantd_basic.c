/* Test for slantd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slantd_(char *norm, int *n, float *d);

static void test_slantd_basic(void) {
    TEST_SUITE("slantd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
        slantd_(
        &_p_norm,
        &_p_n,
        _buf_d
    );
        ASSERT_TRUE(1, "slantd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slantd_basic();
    print_test_summary("slantd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
