/* Deterministic tests for iladlc_. */
#include "../test_common.h"

extern int iladlc_(int *m, int *n, double *a, int *lda);

static void test_iladlc_basic(void) {
    TEST_SUITE("iladlc_ basic");

    TEST_CASE("Finds the last non-zero column before a zero tail");
    {
        int m = 3;
        int n = 4;
        int lda = 3;
        double a[12] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0};

        ASSERT_EQ_INT(3, iladlc_(&m, &n, a, &lda), "iladlc_ skips the trailing zero column");
    }

    TEST_CASE("Returns the final column when the trailing corner is non-zero");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        double a[6] = {0.0, 0.0, 0.0, 0.0, 5.0, 0.0};

        ASSERT_EQ_INT(3, iladlc_(&m, &n, a, &lda), "iladlc_ returns the last column on the corner fast path");
    }

    TEST_CASE("Returns zero for an empty row count");
    {
        int m = 0;
        int n = 3;
        int lda = 1;
        double a[1] = {0.0};

        ASSERT_EQ_INT(0, iladlc_(&m, &n, a, &lda), "iladlc_ returns zero when m is zero");
    }
}

int main(void) {
    srand(42);
    test_iladlc_basic();
    print_test_summary("iladlc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
