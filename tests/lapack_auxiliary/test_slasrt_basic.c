/* Test for slasrt_ */
#include "../test_common.h"

extern void slasrt_(const char *id, const int *n, float *d, int *info);

static void test_slasrt_basic(void) {
    TEST_SUITE("slasrt_ basic");
    TEST_CASE("Rejects invalid order code");
    {
        char id = 'X';
        int n = 3;
        float d[3] = {3.0F, 1.0F, 2.0F};
        int info = 0;

        slasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(-1, info, "slasrt invalid id info");
        ASSERT_EQ_FLT(3.0F, d[0], 0.0F, "slasrt invalid id preserves d[0]");
        ASSERT_EQ_FLT(1.0F, d[1], 0.0F, "slasrt invalid id preserves d[1]");
        ASSERT_EQ_FLT(2.0F, d[2], 0.0F, "slasrt invalid id preserves d[2]");
    }
    TEST_CASE("Rejects negative length");
    {
        char id = 'I';
        int n = -2;
        float d[2] = {4.0F, -1.0F};
        int info = 0;

        slasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(-2, info, "slasrt negative n info");
        ASSERT_EQ_FLT(4.0F, d[0], 0.0F, "slasrt negative n preserves d[0]");
        ASSERT_EQ_FLT(-1.0F, d[1], 0.0F, "slasrt negative n preserves d[1]");
    }
    TEST_CASE("Sorts ascending");
    {
        char id = 'I';
        int n = 5;
        float d[5] = {3.0F, -1.0F, 3.0F, 2.5F, 0.0F};
        int info = -1;

        slasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "slasrt ascending info");
        ASSERT_EQ_FLT(-1.0F, d[0], 1.0e-6F, "slasrt ascending d[0]");
        ASSERT_EQ_FLT(0.0F, d[1], 1.0e-6F, "slasrt ascending d[1]");
        ASSERT_EQ_FLT(2.5F, d[2], 1.0e-6F, "slasrt ascending d[2]");
        ASSERT_EQ_FLT(3.0F, d[3], 1.0e-6F, "slasrt ascending d[3]");
        ASSERT_EQ_FLT(3.0F, d[4], 1.0e-6F, "slasrt ascending d[4]");
    }
    TEST_CASE("Sorts descending");
    {
        char id = 'd';
        int n = 4;
        float d[4] = {-2.0F, 7.0F, 1.0F, 1.0F};
        int info = -1;

        slasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "slasrt descending info");
        ASSERT_EQ_FLT(7.0F, d[0], 1.0e-6F, "slasrt descending d[0]");
        ASSERT_EQ_FLT(1.0F, d[1], 1.0e-6F, "slasrt descending d[1]");
        ASSERT_EQ_FLT(1.0F, d[2], 1.0e-6F, "slasrt descending d[2]");
        ASSERT_EQ_FLT(-2.0F, d[3], 1.0e-6F, "slasrt descending d[3]");
    }
    TEST_CASE("Quick return leaves singleton unchanged");
    {
        char id = 'I';
        int n = 1;
        float d[1] = {9.0F};
        int info = -1;

        slasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "slasrt singleton info");
        ASSERT_EQ_FLT(9.0F, d[0], 0.0F, "slasrt singleton value");
    }
}

int main(void) {
    srand(42);
    test_slasrt_basic();
    print_test_summary("slasrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
