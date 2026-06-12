/* Test for slacul_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slacul_(int *m, int *n, float *a, int *lda, float *r);

static void test_slacul_basic(void) {
    TEST_SUITE("slacul_ basic");

    TEST_CASE("scales each row by the absolute value of its factor");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        float a[6] = {1.0F, 2.0F, 7.0F, 3.0F, 4.0F, 7.0F};
        float r[2] = {10.0F, -1.0F};

        slacul_(&m, &n, a, &lda, r);

        ASSERT_EQ_FLT(a[0], 10.0F, 0.0F, "row 0 col 0");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "row 1 col 0");
        ASSERT_EQ_FLT(a[3], 30.0F, 0.0F, "row 0 col 1");
        ASSERT_EQ_FLT(a[4], 4.0F, 0.0F, "row 1 col 1");
        ASSERT_EQ_FLT(a[2], 7.0F, 0.0F, "guard 0");
        ASSERT_EQ_FLT(a[5], 7.0F, 0.0F, "guard 1");
    }

    TEST_CASE("zero scale leaves the target row unchanged");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        float a[2] = {8.0F, 9.0F};
        float r[1] = {0.0F};

        slacul_(&m, &n, a, &lda, r);
        ASSERT_EQ_FLT(a[0], 8.0F, 0.0F, "zero scale col 0");
        ASSERT_EQ_FLT(a[1], 9.0F, 0.0F, "zero scale col 1");
    }
}

int main(void) {
    srand(42);
    test_slacul_basic();
    print_test_summary("slacul_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
