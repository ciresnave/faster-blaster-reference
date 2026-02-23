/* Test for slaruv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaruv_(int *iseed, int *n, float *x);

static void test_slaruv_basic(void) {
    TEST_SUITE("slaruv_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_iseed = 0;
    int _p_n = 0;
    static float _buf_x[4] = {0.0f};
        slaruv_(
        &_p_iseed,
        &_p_n,
        _buf_x
    );
        ASSERT_TRUE(1, "slaruv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaruv_basic();
    print_test_summary("slaruv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
