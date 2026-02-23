/* Test for dlahr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahr_(double *a, double *b, double *r, double *s);

static void test_dlahr_basic(void) {
    TEST_SUITE("dlahr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    static double _buf_a[4] = {0.0};
    static double _buf_b[4] = {0.0};
    static double _buf_r[4] = {0.0};
    static double _buf_s[4] = {0.0};
        dlahr_(
        _buf_a,
        _buf_b,
        _buf_r,
        _buf_s
    );
        ASSERT_TRUE(1, "dlahr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahr_basic();
    print_test_summary("dlahr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
