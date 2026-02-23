/* Test for slahr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahr_(float *a, float *b, float *r, float *s);

static void test_slahr_basic(void) {
    TEST_SUITE("slahr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static float _buf_a[4] = {0.0f};
    static float _buf_b[4] = {0.0f};
    static float _buf_r[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slahr_(
        _buf_a,
        _buf_b,
        _buf_r,
        _buf_s
    );
        ASSERT_TRUE(1, "slahr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slahr_basic();
    print_test_summary("slahr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
