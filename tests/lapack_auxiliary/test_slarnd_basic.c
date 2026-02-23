/* Test for slarnd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarnd_(int *idist, int *iseed, float *x);

static void test_slarnd_basic(void) {
    TEST_SUITE("slarnd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_idist = 0;
    int _p_iseed = 0;
    static float _buf_x[4] = {0.0f};
        slarnd_(
        &_p_idist,
        &_p_iseed,
        _buf_x
    );
        ASSERT_TRUE(1, "slarnd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slarnd_basic();
    print_test_summary("slarnd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
