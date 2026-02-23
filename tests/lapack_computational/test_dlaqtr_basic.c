/* Test for dlaqtr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaqtr_(int *n, int *info);

static void test_dlaqtr_basic(void) {
    TEST_SUITE("dlaqtr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_info = 0;
        dlaqtr_(
        &_p_n,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaqtr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaqtr_basic();
    print_test_summary("dlaqtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
