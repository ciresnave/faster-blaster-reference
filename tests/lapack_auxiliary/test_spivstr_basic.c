/* Test for spivstr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void spivstr_(int *n, int *ipiv, int *perm, int *num_swaps);

static void test_spivstr_basic(void) {
    TEST_SUITE("spivstr_ basic");

    TEST_CASE("builds the permutation and counts swaps");
    {
        int n = 3;
        int ipiv[3] = {2, 2, 3};
        int perm[3] = {0, 0, 0};
        int num_swaps = -1;

        spivstr_(&n, ipiv, perm, &num_swaps);
        ASSERT_EQ_INT(perm[0], 2, "perm[0]");
        ASSERT_EQ_INT(perm[1], 1, "perm[1]");
        ASSERT_EQ_INT(perm[2], 3, "perm[2]");
        ASSERT_EQ_INT(num_swaps, 1, "swap count");
    }

    TEST_CASE("non-positive n leaves outputs unchanged");
    {
        int n = 0;
        int ipiv[1] = {1};
        int perm[1] = {9};
        int num_swaps = 7;

        spivstr_(&n, ipiv, perm, &num_swaps);
        ASSERT_EQ_INT(perm[0], 9, "perm unchanged");
        ASSERT_EQ_INT(num_swaps, 7, "swap count unchanged");
    }
}

int main(void) {
    srand(42);
    test_spivstr_basic();
    print_test_summary("spivstr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
