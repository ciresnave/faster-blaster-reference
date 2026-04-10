/* Test for dlasrt_ */
#include "../test_common.h"

extern void dlasrt_(const char *id, const int *n, double *d, int *info);

static void test_dlasrt_basic(void) {
    TEST_SUITE("dlasrt_ basic");
    TEST_CASE("Rejects invalid order code");
    {
        char id = 'X';
        int n = 3;
        double d[3] = {3.0, 1.0, 2.0};
        int info = 0;

        dlasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(-1, info, "dlasrt invalid id info");
        ASSERT_EQ_DBL(3.0, d[0], 0.0, "dlasrt invalid id preserves d[0]");
        ASSERT_EQ_DBL(1.0, d[1], 0.0, "dlasrt invalid id preserves d[1]");
        ASSERT_EQ_DBL(2.0, d[2], 0.0, "dlasrt invalid id preserves d[2]");
    }
    TEST_CASE("Rejects negative length");
    {
        char id = 'I';
        int n = -2;
        double d[2] = {4.0, -1.0};
        int info = 0;

        dlasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(-2, info, "dlasrt negative n info");
        ASSERT_EQ_DBL(4.0, d[0], 0.0, "dlasrt negative n preserves d[0]");
        ASSERT_EQ_DBL(-1.0, d[1], 0.0, "dlasrt negative n preserves d[1]");
    }
    TEST_CASE("Sorts ascending");
    {
        char id = 'I';
        int n = 5;
        double d[5] = {3.0, -1.0, 3.0, 2.5, 0.0};
        int info = -1;

        dlasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "dlasrt ascending info");
        ASSERT_EQ_DBL(-1.0, d[0], 1.0e-12, "dlasrt ascending d[0]");
        ASSERT_EQ_DBL(0.0, d[1], 1.0e-12, "dlasrt ascending d[1]");
        ASSERT_EQ_DBL(2.5, d[2], 1.0e-12, "dlasrt ascending d[2]");
        ASSERT_EQ_DBL(3.0, d[3], 1.0e-12, "dlasrt ascending d[3]");
        ASSERT_EQ_DBL(3.0, d[4], 1.0e-12, "dlasrt ascending d[4]");
    }
    TEST_CASE("Sorts descending");
    {
        char id = 'd';
        int n = 4;
        double d[4] = {-2.0, 7.0, 1.0, 1.0};
        int info = -1;

        dlasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "dlasrt descending info");
        ASSERT_EQ_DBL(7.0, d[0], 1.0e-12, "dlasrt descending d[0]");
        ASSERT_EQ_DBL(1.0, d[1], 1.0e-12, "dlasrt descending d[1]");
        ASSERT_EQ_DBL(1.0, d[2], 1.0e-12, "dlasrt descending d[2]");
        ASSERT_EQ_DBL(-2.0, d[3], 1.0e-12, "dlasrt descending d[3]");
    }
    TEST_CASE("Quick return leaves singleton unchanged");
    {
        char id = 'I';
        int n = 1;
        double d[1] = {9.0};
        int info = -1;

        dlasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "dlasrt singleton info");
        ASSERT_EQ_DBL(9.0, d[0], 0.0, "dlasrt singleton value");
    }
}

int main(void) {
    srand(42);
    test_dlasrt_basic();
    print_test_summary("dlasrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
