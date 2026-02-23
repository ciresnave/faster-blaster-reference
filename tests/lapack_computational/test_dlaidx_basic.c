/* Test for dlaidx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaidx_(int *n, int *info);

static void test_dlaidx_basic(void) {
    TEST_SUITE("dlaidx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_info = 0;
        dlaidx_(
        &_p_n,
        &_p_info
    );
        ASSERT_TRUE(1, "dlaidx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaidx_basic();
    print_test_summary("dlaidx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
