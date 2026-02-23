/* Test for spivstr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spivstr_(int *n, int *ipiv, int *perm, int *num_swaps);

static void test_spivstr_basic(void) {
    TEST_SUITE("spivstr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_ipiv = 0;
    int _p_perm = 0;
    int _p_num_swaps = 0;
        spivstr_(
        &_p_n,
        &_p_ipiv,
        &_p_perm,
        &_p_num_swaps
    );
        ASSERT_TRUE(1, "spivstr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spivstr_basic();
    print_test_summary("spivstr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
