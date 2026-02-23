/* Test for cbserr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cbserr_(char *srname, int *info);

static void test_cbserr_basic(void) {
    TEST_SUITE("cbserr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_srname = 'N';
    int _p_info = 0;
        cbserr_(
        &_p_srname,
        &_p_info
    );
        ASSERT_TRUE(1, "cbserr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cbserr_basic();
    print_test_summary("cbserr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
