/* Test for dlayri_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlayri_(int *m, int *n, int *k, double *a, int *lda);

static void test_dlayri_basic(void) {
    TEST_SUITE("dlayri_ basic");
    TEST_CASE("writes layer indices into the selected column only");
    {
        int m = 5;
        int n = 4;
        int k = 1;
        int lda = 6;
        double a[24] = {-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0,
                        -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0};

        dlayri_(&m, &n, &k, a, &lda);
        ASSERT_EQ_DBL(a[6], 0.0, 0.0, "row 0 layer");
        ASSERT_EQ_DBL(a[7], 1.0, 0.0, "row 1 layer");
        ASSERT_EQ_DBL(a[8], 1.0, 0.0, "row 2 layer");
        ASSERT_EQ_DBL(a[9], 2.0, 0.0, "row 3 layer");
        ASSERT_EQ_DBL(a[10], -1.0, 0.0, "row 4 unchanged when i >= n");
        ASSERT_EQ_DBL(a[0], -1.0, 0.0, "other columns preserved");
        ASSERT_EQ_DBL(a[12], -1.0, 0.0, "next column preserved");
    }

    TEST_CASE("k at or beyond n leaves the matrix unchanged");
    {
        int m = 4;
        int n = 4;
        int k = 4;
        int lda = 4;
        double a[16] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0};

        dlayri_(&m, &n, &k, a, &lda);
        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "k>=n preserves a[0]");
        ASSERT_EQ_DBL(a[5], 6.0, 0.0, "k>=n preserves a[5]");
        ASSERT_EQ_DBL(a[15], 16.0, 0.0, "k>=n preserves a[15]");
    }
}

int main(void) {
    srand(42);
    test_dlayri_basic();
    print_test_summary("dlayri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
