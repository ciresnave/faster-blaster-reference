/* Test for sgejp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgejp_(int *m, int *n, float *a, int *lda, int *piv, int *info);

static void test_sgejp_basic(void) {
    TEST_SUITE("sgejp_ basic");

    TEST_CASE("invalid dimensions report the documented argument index");
    {
        int m = -1;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        int piv[1] = {0};
        int info = 0;

        sgejp_(&m, &n, a, &lda, piv, &info);
        ASSERT_EQ_INT(-1, info, "sgejp_ negative m info");

        m = 1;
        n = -1;
        info = 0;
        sgejp_(&m, &n, a, &lda, piv, &info);
        ASSERT_EQ_INT(-2, info, "sgejp_ negative n info");

        n = 1;
        lda = 0;
        info = 0;
        sgejp_(&m, &n, a, &lda, piv, &info);
        ASSERT_EQ_INT(-4, info, "sgejp_ short lda info");
    }

    TEST_CASE("m=0 initializes pivot indices and returns");
    {
        int m = 0;
        int n = 2;
        float a[1] = {1.0F};
        int lda = 0;
        int piv[2] = {-1, -1};
        int info = -1;

        sgejp_(&m, &n, a, &lda, piv, &info);

        ASSERT_EQ_INT(0, info, "sgejp_ m=0 info");
        ASSERT_EQ_INT(1, piv[0], "sgejp_ m=0 piv[0]");
        ASSERT_EQ_INT(2, piv[1], "sgejp_ m=0 piv[1]");
    }

    TEST_CASE("valid input swaps the largest norm column to the front");
    {
        int m = 2;
        int n = 2;
        float a[4] = {1.0F, 0.0F, 0.0F, 3.0F};
        int lda = 2;
        int piv[2] = {-1, -1};
        int info = -1;

        sgejp_(&m, &n, a, &lda, piv, &info);

        ASSERT_EQ_INT(0, info, "sgejp_ valid info");
        ASSERT_EQ_FLT(a[0], 0.0F, 0.0F, "sgejp_ swapped column 0 row 0");
        ASSERT_EQ_FLT(a[1], 3.0F, 0.0F, "sgejp_ swapped column 0 row 1");
        ASSERT_EQ_FLT(a[2], 1.0F, 0.0F, "sgejp_ swapped column 1 row 0");
        ASSERT_EQ_FLT(a[3], 0.0F, 0.0F, "sgejp_ swapped column 1 row 1");
        ASSERT_EQ_INT(2, piv[0], "sgejp_ swapped piv[0]");
        ASSERT_EQ_INT(1, piv[1], "sgejp_ swapped piv[1]");
    }
}

int main(void) {
    srand(42);
    test_sgejp_basic();
    print_test_summary("sgejp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
