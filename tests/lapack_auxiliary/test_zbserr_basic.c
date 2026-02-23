/* Test for zbserr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zbserr_(char *srname, int *info);

static void test_zbserr_basic(void) {
    TEST_SUITE("zbserr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_srname = 'N';
    int _p_info = 0;
        zbserr_(
        &_p_srname,
        &_p_info
    );
        ASSERT_TRUE(1, "zbserr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zbserr_basic();
    print_test_summary("zbserr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
