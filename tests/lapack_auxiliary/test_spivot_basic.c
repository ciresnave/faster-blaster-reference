/* Test for spivot_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void spivot_(int *n, float *a, int *lda, int *ipiv);

static void test_spivot_basic(void) {
    TEST_SUITE("spivot_ basic");

    TEST_CASE("applies successive row swaps in column-major storage");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2] = {2, 2};
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        spivot_(&n, a, &lda, ipiv);
        ASSERT_EQ_FLT(a[0], 2.0F, 0.0F, "col 0 row 0");
        ASSERT_EQ_FLT(a[1], 1.0F, 0.0F, "col 0 row 1");
        ASSERT_EQ_FLT(a[2], 4.0F, 0.0F, "col 1 row 0");
        ASSERT_EQ_FLT(a[3], 3.0F, 0.0F, "col 1 row 1");
    }

    TEST_CASE("non-positive n or short lda leaves matrix unchanged");
    {
        int n = 0;
        int lda = 1;
        int ipiv[1] = {1};
        float a[1] = {8.0F};

        spivot_(&n, a, &lda, ipiv);
        ASSERT_EQ_FLT(a[0], 8.0F, 0.0F, "zero n quick return");

        n = 2;
        lda = 1;
        float b[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        int ipiv2[2] = {2, 2};
        spivot_(&n, b, &lda, ipiv2);
        ASSERT_EQ_FLT(b[0], 1.0F, 0.0F, "short lda preserves matrix");
        ASSERT_EQ_FLT(b[1], 2.0F, 0.0F, "short lda preserves matrix row 1");
    }
}

int main(void) {
    srand(42);
    test_spivot_basic();
    print_test_summary("spivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
