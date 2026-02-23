/* Test for slaks_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaks_(int *n, float *d, float *e, int *k, float *c, float *s);

static void test_slaks_basic(void) {
    TEST_SUITE("slaks_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    int _p_k = 0;
    static float _buf_c[4] = {0.0f};
    static float _buf_s[4] = {0.0f};
        slaks_(
        &_p_n,
        _buf_d,
        _buf_e,
        &_p_k,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "slaks_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slaks_basic();
    print_test_summary("slaks_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
