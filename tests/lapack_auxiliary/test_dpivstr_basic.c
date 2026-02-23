/* Test for dpivstr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpivstr_(int *n, int *ipiv, int *perm, int *num_swaps);

static void test_dpivstr_basic(void) {
    TEST_SUITE("dpivstr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_ipiv = 0;
    int _p_perm = 0;
    int _p_num_swaps = 0;
        dpivstr_(
        &_p_n,
        &_p_ipiv,
        &_p_perm,
        &_p_num_swaps
    );
        ASSERT_TRUE(1, "dpivstr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpivstr_basic();
    print_test_summary("dpivstr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
