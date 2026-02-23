/* Test for cpivstr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cpivstr_(int *n, int *ipiv, int *info);

static void test_cpivstr_basic(void) {
    TEST_SUITE("cpivstr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_ipiv = 0;
    int _p_info = 0;
        cpivstr_(
        &_p_n,
        &_p_ipiv,
        &_p_info
    );
        ASSERT_TRUE(1, "cpivstr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cpivstr_basic();
    print_test_summary("cpivstr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
