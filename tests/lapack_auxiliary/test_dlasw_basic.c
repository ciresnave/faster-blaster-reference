/* Tests for dlasw_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlasw_(int *n, double *a, int *lda, int *k1, int *k2);

static void test_dlasw_basic(void) {
    TEST_SUITE("dlasw_ basic");

    TEST_CASE("Swaps the requested 1-based rows across all columns");
    {
        int n = 3;
        int lda = 3;
        int k1 = 1;
        int k2 = 3;
        double a[9] = {
            1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0,
        };

        dlasw_(&n, a, &lda, &k1, &k2);

        ASSERT_EQ_DBL(a[0], 3.0, 0.0, "dlasw swaps row 1 col 1");
        ASSERT_EQ_DBL(a[1], 2.0, 0.0, "dlasw preserves middle row col 1");
        ASSERT_EQ_DBL(a[2], 1.0, 0.0, "dlasw swaps row 3 col 1");
        ASSERT_EQ_DBL(a[3], 6.0, 0.0, "dlasw swaps row 1 col 2");
        ASSERT_EQ_DBL(a[4], 5.0, 0.0, "dlasw preserves middle row col 2");
        ASSERT_EQ_DBL(a[5], 4.0, 0.0, "dlasw swaps row 3 col 2");
        ASSERT_EQ_DBL(a[6], 9.0, 0.0, "dlasw swaps row 1 col 3");
        ASSERT_EQ_DBL(a[7], 8.0, 0.0, "dlasw preserves middle row col 3");
        ASSERT_EQ_DBL(a[8], 7.0, 0.0, "dlasw swaps row 3 col 3");
    }

    TEST_CASE("Returns immediately for trivial or invalid swaps");
    {
        int n = 3;
        int lda = 3;
        int k1 = 2;
        int k2 = 2;
        double a[9] = {
            1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0,
        };

        dlasw_(&n, a, &lda, &k1, &k2);

        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlasw no-op leaves element 0");
        ASSERT_EQ_DBL(a[4], 5.0, 0.0, "dlasw no-op leaves middle element");
        ASSERT_EQ_DBL(a[8], 9.0, 0.0, "dlasw no-op leaves final element");
    }
}

int main(void) {
    srand(42);
    test_dlasw_basic();
    print_test_summary("dlasw_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
