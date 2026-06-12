/* Test for slaccl_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slaccl_(int *m, int *n, float *a, int *lda, float *c);

static void test_slaccl_basic(void) {
    TEST_SUITE("slaccl_ basic");

    TEST_CASE("scales each column by the absolute value of its factor");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        float a[6] = {1.0F, 2.0F, 7.0F, 3.0F, 4.0F, 7.0F};
        float c[2] = {10.0F, -1.0F};

        slaccl_(&m, &n, a, &lda, c);

        ASSERT_EQ_FLT(a[0], 10.0F, 0.0F, "col 0 row 0");
        ASSERT_EQ_FLT(a[1], 20.0F, 0.0F, "col 0 row 1");
        ASSERT_EQ_FLT(a[3], 3.0F, 0.0F, "col 1 row 0");
        ASSERT_EQ_FLT(a[4], 4.0F, 0.0F, "col 1 row 1");
        ASSERT_EQ_FLT(a[2], 7.0F, 0.0F, "guard 0");
        ASSERT_EQ_FLT(a[5], 7.0F, 0.0F, "guard 1");
    }

    TEST_CASE("zero scale leaves the target column unchanged");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        float a[2] = {8.0F, 9.0F};
        float c[1] = {0.0F};

        slaccl_(&m, &n, a, &lda, c);
        ASSERT_EQ_FLT(a[0], 8.0F, 0.0F, "zero scale row 0");
        ASSERT_EQ_FLT(a[1], 9.0F, 0.0F, "zero scale row 1");
    }
}

int main(void) {
    srand(42);
    test_slaccl_basic();
    print_test_summary("slaccl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
