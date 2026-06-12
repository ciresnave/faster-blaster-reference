/* Test for slayri_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slayri_(int *m, int *n, int *k, float *a, int *lda);

static void test_slayri_basic(void) {
    TEST_SUITE("slayri_ basic");
    TEST_CASE("writes layer indices into the selected column only");
    {
        int m = 5;
        int n = 4;
        int k = 1;
        int lda = 6;
        float a[24] = {-1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F,
                       -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F};

        slayri_(&m, &n, &k, a, &lda);
        ASSERT_EQ_FLT(a[6], 0.0F, 0.0F, "row 0 layer");
        ASSERT_EQ_FLT(a[7], 1.0F, 0.0F, "row 1 layer");
        ASSERT_EQ_FLT(a[8], 1.0F, 0.0F, "row 2 layer");
        ASSERT_EQ_FLT(a[9], 2.0F, 0.0F, "row 3 layer");
        ASSERT_EQ_FLT(a[10], -1.0F, 0.0F, "row 4 unchanged when i >= n");
        ASSERT_EQ_FLT(a[0], -1.0F, 0.0F, "other columns preserved");
        ASSERT_EQ_FLT(a[12], -1.0F, 0.0F, "next column preserved");
    }

    TEST_CASE("k at or beyond n leaves the matrix unchanged");
    {
        int m = 4;
        int n = 4;
        int k = 4;
        int lda = 4;
        float a[16] = {1.0F, 2.0F,  3.0F,  4.0F,  5.0F,  6.0F,  7.0F,  8.0F,
                       9.0F, 10.0F, 11.0F, 12.0F, 13.0F, 14.0F, 15.0F, 16.0F};

        slayri_(&m, &n, &k, a, &lda);
        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "k>=n preserves a[0]");
        ASSERT_EQ_FLT(a[5], 6.0F, 0.0F, "k>=n preserves a[5]");
        ASSERT_EQ_FLT(a[15], 16.0F, 0.0F, "k>=n preserves a[15]");
    }
}

int main(void) {
    srand(42);
    test_slayri_basic();
    print_test_summary("slayri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
