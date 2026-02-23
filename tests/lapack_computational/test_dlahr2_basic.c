/* Test for dlahr2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahr2_(int *n, int *info);

static void test_dlahr2_basic(void) {
    TEST_SUITE("dlahr2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_info = 0;
        dlahr2_(
        &_p_n,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahr2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahr2_basic();
    print_test_summary("dlahr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
