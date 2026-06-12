/* Test for dpivot_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dpivot_(int *n, double *a, int *lda, int *ipiv);

static void test_dpivot_basic(void) {
    TEST_SUITE("dpivot_ basic");

    TEST_CASE("applies successive row swaps in column-major storage");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2] = {2, 2};
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dpivot_(&n, a, &lda, ipiv);
        ASSERT_EQ_DBL(a[0], 2.0, 0.0, "col 0 row 0");
        ASSERT_EQ_DBL(a[1], 1.0, 0.0, "col 0 row 1");
        ASSERT_EQ_DBL(a[2], 4.0, 0.0, "col 1 row 0");
        ASSERT_EQ_DBL(a[3], 3.0, 0.0, "col 1 row 1");
    }

    TEST_CASE("non-positive n or short lda leaves matrix unchanged");
    {
        int n = 0;
        int lda = 1;
        int ipiv[1] = {1};
        double a[1] = {8.0};

        dpivot_(&n, a, &lda, ipiv);
        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "zero n quick return");

        n = 2;
        lda = 1;
        double b[4] = {1.0, 2.0, 3.0, 4.0};
        int ipiv2[2] = {2, 2};
        dpivot_(&n, b, &lda, ipiv2);
        ASSERT_EQ_DBL(b[0], 1.0, 0.0, "short lda preserves matrix");
        ASSERT_EQ_DBL(b[1], 2.0, 0.0, "short lda preserves matrix row 1");
    }
}

int main(void) {
    srand(42);
    test_dpivot_basic();
    print_test_summary("dpivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
