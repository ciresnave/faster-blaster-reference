/* Test for dgejp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgejp_(int *m, int *n, double *a, int *lda, int *piv, int *info);

static void test_dgejp_basic(void) {
    TEST_SUITE("dgejp_ basic");

    TEST_CASE("invalid dimensions report the documented argument index");
    {
        int m = -1;
        int n = 0;
        double a[1] = {1.0};
        int lda = 1;
        int piv[1] = {0};
        int info = 0;

        dgejp_(&m, &n, a, &lda, piv, &info);
        ASSERT_EQ_INT(-1, info, "dgejp_ negative m info");

        m = 1;
        n = -1;
        info = 0;
        dgejp_(&m, &n, a, &lda, piv, &info);
        ASSERT_EQ_INT(-2, info, "dgejp_ negative n info");

        n = 1;
        lda = 0;
        info = 0;
        dgejp_(&m, &n, a, &lda, piv, &info);
        ASSERT_EQ_INT(-4, info, "dgejp_ short lda info");
    }

    TEST_CASE("m=0 initializes pivot indices and returns");
    {
        int m = 0;
        int n = 2;
        double a[1] = {1.0};
        int lda = 0;
        int piv[2] = {-1, -1};
        int info = -1;

        dgejp_(&m, &n, a, &lda, piv, &info);

        ASSERT_EQ_INT(0, info, "dgejp_ m=0 info");
        ASSERT_EQ_INT(1, piv[0], "dgejp_ m=0 piv[0]");
        ASSERT_EQ_INT(2, piv[1], "dgejp_ m=0 piv[1]");
    }

    TEST_CASE("valid input swaps the largest norm column to the front");
    {
        int m = 2;
        int n = 2;
        double a[4] = {1.0, 0.0, 0.0, 3.0};
        int lda = 2;
        int piv[2] = {-1, -1};
        int info = -1;

        dgejp_(&m, &n, a, &lda, piv, &info);

        ASSERT_EQ_INT(0, info, "dgejp_ valid info");
        ASSERT_EQ_DBL(a[0], 0.0, 0.0, "dgejp_ swapped column 0 row 0");
        ASSERT_EQ_DBL(a[1], 3.0, 0.0, "dgejp_ swapped column 0 row 1");
        ASSERT_EQ_DBL(a[2], 1.0, 0.0, "dgejp_ swapped column 1 row 0");
        ASSERT_EQ_DBL(a[3], 0.0, 0.0, "dgejp_ swapped column 1 row 1");
        ASSERT_EQ_INT(2, piv[0], "dgejp_ swapped piv[0]");
        ASSERT_EQ_INT(1, piv[1], "dgejp_ swapped piv[1]");
    }
}

int main(void) {
    srand(42);
    test_dgejp_basic();
    print_test_summary("dgejp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
