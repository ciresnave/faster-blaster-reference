/* Test for dpivstr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dpivstr_(int *n, int *ipiv, int *perm, int *num_swaps);

static void test_dpivstr_basic(void) {
    TEST_SUITE("dpivstr_ basic");

    TEST_CASE("builds the permutation and counts successive swaps");
    {
        int n = 3;
        int ipiv[3] = {2, 1, 3};
        int perm[3] = {0, 0, 0};
        int num_swaps = -1;

        dpivstr_(&n, ipiv, perm, &num_swaps);
        ASSERT_EQ_INT(perm[0], 1, "perm[0]");
        ASSERT_EQ_INT(perm[1], 2, "perm[1]");
        ASSERT_EQ_INT(perm[2], 3, "perm[2]");
        ASSERT_EQ_INT(num_swaps, 2, "swap count");
    }

    TEST_CASE("non-positive n leaves outputs unchanged");
    {
        int n = -1;
        int ipiv[1] = {1};
        int perm[1] = {9};
        int num_swaps = 7;

        dpivstr_(&n, ipiv, perm, &num_swaps);
        ASSERT_EQ_INT(perm[0], 9, "perm unchanged");
        ASSERT_EQ_INT(num_swaps, 7, "swap count unchanged");
    }
}

int main(void) {
    srand(42);
    test_dpivstr_basic();
    print_test_summary("dpivstr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
