/* Test for sbase_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sbase_(float *x, int *ibase, float *fbase);

static void test_sbase_basic(void) {
    TEST_SUITE("sbase_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_x[4] = {0.0f};
    int _p_ibase = 0;
    static float _buf_fbase[4] = {0.0f};
        sbase_(
        _buf_x,
        &_p_ibase,
        _buf_fbase
    );
        ASSERT_TRUE(1, "sbase_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sbase_basic();
    print_test_summary("sbase_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
