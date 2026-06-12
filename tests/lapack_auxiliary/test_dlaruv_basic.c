/* Tests for dlaruv_ */
#include "../test_common.h"
extern void dlaruv_(int *iseed, int *n, double *x);

static void test_dlaruv_basic(void) {
    TEST_SUITE("dlaruv_ basic");

    TEST_CASE("Generates a deterministic sequence and updates the final seed");
    {
        int iseed[4] = {1, 2, 3, 5};
        int n = 3;
        double x[3] = {-1.0, -1.0, -1.0};

        dlaruv_(iseed, &n, x);

        ASSERT_EQ_DBL(x[0], 0.6866396027342354, 1.0e-15, "dlaruv emits expected first element");
        ASSERT_EQ_DBL(x[1], 0.9104670537402519, 1.0e-15, "dlaruv emits expected second element");
        ASSERT_EQ_DBL(x[2], 0.7793340567695886, 1.0e-15, "dlaruv emits expected third element");
        ASSERT_TRUE(x[0] > 0.0 && x[0] < 1.0, "dlaruv first value lies in (0,1)");
        ASSERT_TRUE(x[1] > 0.0 && x[1] < 1.0, "dlaruv second value lies in (0,1)");
        ASSERT_TRUE(x[2] > 0.0 && x[2] < 1.0, "dlaruv third value lies in (0,1)");

        ASSERT_EQ_INT(iseed[0], 3192, "dlaruv updates final seed[0]");
        ASSERT_EQ_INT(iseed[1], 623, "dlaruv updates final seed[1]");
        ASSERT_EQ_INT(iseed[2], 3303, "dlaruv updates final seed[2]");
        ASSERT_EQ_INT(iseed[3], 3073, "dlaruv updates final seed[3]");
    }

    TEST_CASE("Leaves data unchanged on nonpositive length");
    {
        int iseed[4] = {17, 19, 21, 23};
        int n = 0;
        double x[2] = {3.0, 4.0};

        dlaruv_(iseed, &n, x);

        ASSERT_EQ_INT(iseed[0], 17, "dlaruv preserves seed[0] on zero length");
        ASSERT_EQ_INT(iseed[1], 19, "dlaruv preserves seed[1] on zero length");
        ASSERT_EQ_INT(iseed[2], 21, "dlaruv preserves seed[2] on zero length");
        ASSERT_EQ_INT(iseed[3], 23, "dlaruv preserves seed[3] on zero length");
        ASSERT_EQ_DBL(x[0], 3.0, 0.0, "dlaruv preserves first element on zero length");
        ASSERT_EQ_DBL(x[1], 4.0, 0.0, "dlaruv preserves second element on zero length");
    }
}

int main(void) {
    test_dlaruv_basic();
    print_test_summary("dlaruv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
