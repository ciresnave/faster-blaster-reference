/* Tests for slasw_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slasw_(int *n, float *a, int *lda, int *k1, int *k2);

static void test_slasw_basic(void) {
    TEST_SUITE("slasw_ basic");

    TEST_CASE("Swaps the requested 1-based rows across all columns");
    {
        int n = 3;
        int lda = 3;
        int k1 = 1;
        int k2 = 3;
        float a[9] = {
            1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F,
        };

        slasw_(&n, a, &lda, &k1, &k2);

        ASSERT_EQ_FLT(a[0], 3.0F, 0.0F, "slasw swaps row 1 col 1");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "slasw preserves middle row col 1");
        ASSERT_EQ_FLT(a[2], 1.0F, 0.0F, "slasw swaps row 3 col 1");
        ASSERT_EQ_FLT(a[3], 6.0F, 0.0F, "slasw swaps row 1 col 2");
        ASSERT_EQ_FLT(a[4], 5.0F, 0.0F, "slasw preserves middle row col 2");
        ASSERT_EQ_FLT(a[5], 4.0F, 0.0F, "slasw swaps row 3 col 2");
        ASSERT_EQ_FLT(a[6], 9.0F, 0.0F, "slasw swaps row 1 col 3");
        ASSERT_EQ_FLT(a[7], 8.0F, 0.0F, "slasw preserves middle row col 3");
        ASSERT_EQ_FLT(a[8], 7.0F, 0.0F, "slasw swaps row 3 col 3");
    }

    TEST_CASE("Returns immediately for trivial or invalid swaps");
    {
        int n = 3;
        int lda = 3;
        int k1 = 2;
        int k2 = 2;
        float a[9] = {
            1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F,
        };

        slasw_(&n, a, &lda, &k1, &k2);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "slasw no-op leaves element 0");
        ASSERT_EQ_FLT(a[4], 5.0F, 0.0F, "slasw no-op leaves middle element");
        ASSERT_EQ_FLT(a[8], 9.0F, 0.0F, "slasw no-op leaves final element");
    }
}

int main(void) {
    srand(42);
    test_slasw_basic();
    print_test_summary("slasw_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
