/* Test for slasq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq_(int *n, int *info);

static void test_slasq_basic(void) {
    TEST_SUITE("slasq_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_info = 0;
        slasq_(
        &_p_n,
        &_p_info
    );
        ASSERT_TRUE(1, "slasq_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasq_basic();
    print_test_summary("slasq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
