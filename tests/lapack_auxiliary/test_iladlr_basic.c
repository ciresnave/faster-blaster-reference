/* Deterministic tests for iladlr_. */
#include "../test_common.h"

extern int iladlr_(int *m, int *n, double *a, int *lda);

static void test_iladlr_basic(void) {
    TEST_SUITE("iladlr_ basic");

    TEST_CASE("Finds the last non-zero row before a zero tail");
    {
        int m = 4;
        int n = 3;
        int lda = 4;
        double a[12] = {1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        ASSERT_EQ_INT(2, iladlr_(&m, &n, a, &lda), "iladlr_ skips the trailing zero rows");
    }

    TEST_CASE("Returns the final row when a trailing corner is non-zero");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        double a[6] = {0.0, 0.0, 5.0, 0.0, 0.0, 0.0};

        ASSERT_EQ_INT(3, iladlr_(&m, &n, a, &lda), "iladlr_ returns the last row on the corner fast path");
    }

    TEST_CASE("Returns zero for an empty column count");
    {
        int m = 3;
        int n = 0;
        int lda = 3;
        double a[1] = {0.0};

        ASSERT_EQ_INT(0, iladlr_(&m, &n, a, &lda), "iladlr_ returns zero when n is zero");
    }
}

int main(void) {
    srand(42);
    test_iladlr_basic();
    print_test_summary("iladlr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
