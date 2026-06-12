/* Deterministic tests for dlu1up_. */
#include "../test_common.h"

extern void dlu1up_(int *m, int *n, double *lu, int *ldu, double *y, int *k, int *info);

static void test_dlu1up_basic(void) {
    TEST_SUITE("dlu1up_ basic");

    TEST_CASE("Rejects out-of-range update index");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 1;
        int info = 0;
        double lu[1] = {2.0};
        double y[1] = {4.0};

        dlu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "dlu1up_ rejects k outside matrix width");
    }

    TEST_CASE("Rejects missing LU storage");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = 0;
        double y[1] = {4.0};

        dlu1up_(&m, &n, NULL, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "dlu1up_ rejects null LU storage");
    }

    TEST_CASE("Single-entry update applies scalar correction");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = -1;
        double lu[1] = {2.0};
        double y[1] = {4.0};

        dlu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, 0, "dlu1up_ accepts 1x1 update");
        ASSERT_EQ_DBL(lu[0], 4.0, 1.0E-12, "dlu1up_ updates the pivot entry");
    }
}

int main(void) {
    test_dlu1up_basic();
    print_test_summary("dlu1up_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
