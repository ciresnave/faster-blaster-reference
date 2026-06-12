/* Deterministic tests for slu1up_. */
#include "../test_common.h"

extern void slu1up_(int *m, int *n, float *lu, int *ldu, float *y, int *k, int *info);

static void test_slu1up_basic(void) {
    TEST_SUITE("slu1up_ basic");

    TEST_CASE("Rejects out-of-range update index");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 1;
        int info = 0;
        float lu[1] = {2.0F};
        float y[1] = {4.0F};

        slu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "slu1up_ rejects k outside matrix width");
    }

    TEST_CASE("Rejects missing LU storage");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = 0;
        float y[1] = {4.0F};

        slu1up_(&m, &n, NULL, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "slu1up_ rejects null LU storage");
    }

    TEST_CASE("Single-entry update applies scalar correction");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = -1;
        float lu[1] = {2.0F};
        float y[1] = {4.0F};

        slu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, 0, "slu1up_ accepts 1x1 update");
        ASSERT_EQ_FLT(lu[0], 4.0F, 1.0E-6F, "slu1up_ updates the pivot entry");
    }
}

int main(void) {
    test_slu1up_basic();
    print_test_summary("slu1up_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
