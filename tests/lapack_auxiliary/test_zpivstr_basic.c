/* Test for zpivstr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zpivstr_(int *n, int *ipiv, int *perm, int *num_swaps);

static void test_zpivstr_basic(void) {
    TEST_SUITE("zpivstr_ basic");

    TEST_CASE("builds the permutation and ignores out-of-range pivots");
    {
        int n = 3;
        int ipiv[3] = {2, 5, 3};
        int perm[3] = {0, 0, 0};
        int num_swaps = -1;

        zpivstr_(&n, ipiv, perm, &num_swaps);
        ASSERT_EQ_INT(perm[0], 2, "perm[0]");
        ASSERT_EQ_INT(perm[1], 1, "perm[1]");
        ASSERT_EQ_INT(perm[2], 3, "perm[2]");
        ASSERT_EQ_INT(num_swaps, 1, "swap count");
    }

    TEST_CASE("null pointers report the sentinel error and zero size clears swaps");
    {
        int n = 3;
        int ipiv[3] = {1, 2, 3};
        int perm[3] = {9, 9, 9};
        int num_swaps = 4;

        zpivstr_(&n, NULL, perm, &num_swaps);
        ASSERT_EQ_INT(num_swaps, -1, "null ipiv sentinel");

        n = 0;
        num_swaps = 4;
        zpivstr_(&n, ipiv, perm, &num_swaps);
        ASSERT_EQ_INT(num_swaps, 0, "zero size clears swap count");
        ASSERT_EQ_INT(perm[0], 9, "perm unchanged for zero size");
    }
}

int main(void) {
    srand(42);
    test_zpivstr_basic();
    print_test_summary("zpivstr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
