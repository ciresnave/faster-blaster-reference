/* Test for dlarnd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarnd_(int *idist, int *iseed, double *x);

static void test_dlarnd_basic(void) {
    TEST_SUITE("dlarnd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_idist = 0;
    int _p_iseed = 0;
    static double _buf_x[4] = {0.0};
        dlarnd_(
        &_p_idist,
        &_p_iseed,
        _buf_x
    );
        ASSERT_TRUE(1, "dlarnd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlarnd_basic();
    print_test_summary("dlarnd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
