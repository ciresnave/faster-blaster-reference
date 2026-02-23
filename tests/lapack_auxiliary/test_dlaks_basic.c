/* Test for dlaks_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaks_(int *n, double *d, double *e, int *k, double *c, double *s);

static void test_dlaks_basic(void) {
    TEST_SUITE("dlaks_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    int _p_k = 0;
    static double _buf_c[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlaks_(
        &_p_n,
        _buf_d,
        _buf_e,
        &_p_k,
        _buf_c,
        _buf_s
    );
        ASSERT_TRUE(1, "dlaks_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaks_basic();
    print_test_summary("dlaks_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
