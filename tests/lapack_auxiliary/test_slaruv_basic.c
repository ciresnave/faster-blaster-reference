/* Tests for slaruv_ */
#include "../test_common.h"
extern void slaruv_(int *iseed, int *n, float *x);

static void test_slaruv_basic(void) {
    TEST_SUITE("slaruv_ basic");

    TEST_CASE("Generates a deterministic sequence and updates the final seed");
    {
        int iseed[4] = {1, 2, 3, 5};
        int n = 3;
        float x[3] = {-1.0F, -1.0F, -1.0F};

        slaruv_(iseed, &n, x);

        ASSERT_EQ_FLT(x[0], 0.6866396027342354F, 1.0e-6F, "slaruv emits expected first element");
        ASSERT_EQ_FLT(x[1], 0.9104670537402519F, 1.0e-6F, "slaruv emits expected second element");
        ASSERT_EQ_FLT(x[2], 0.7793340567695886F, 1.0e-6F, "slaruv emits expected third element");
        ASSERT_TRUE(x[0] > 0.0F && x[0] < 1.0F, "slaruv first value lies in (0,1)");
        ASSERT_TRUE(x[1] > 0.0F && x[1] < 1.0F, "slaruv second value lies in (0,1)");
        ASSERT_TRUE(x[2] > 0.0F && x[2] < 1.0F, "slaruv third value lies in (0,1)");

        ASSERT_EQ_INT(iseed[0], 3192, "slaruv updates final seed[0]");
        ASSERT_EQ_INT(iseed[1], 623, "slaruv updates final seed[1]");
        ASSERT_EQ_INT(iseed[2], 3303, "slaruv updates final seed[2]");
        ASSERT_EQ_INT(iseed[3], 3073, "slaruv updates final seed[3]");
    }

    TEST_CASE("Leaves data unchanged on nonpositive length");
    {
        int iseed[4] = {17, 19, 21, 23};
        int n = 0;
        float x[2] = {3.0F, 4.0F};

        slaruv_(iseed, &n, x);

        ASSERT_EQ_INT(iseed[0], 17, "slaruv preserves seed[0] on zero length");
        ASSERT_EQ_INT(iseed[1], 19, "slaruv preserves seed[1] on zero length");
        ASSERT_EQ_INT(iseed[2], 21, "slaruv preserves seed[2] on zero length");
        ASSERT_EQ_INT(iseed[3], 23, "slaruv preserves seed[3] on zero length");
        ASSERT_EQ_FLT(x[0], 3.0F, 0.0F, "slaruv preserves first element on zero length");
        ASSERT_EQ_FLT(x[1], 4.0F, 0.0F, "slaruv preserves second element on zero length");
    }
}

int main(void) {
    test_slaruv_basic();
    print_test_summary("slaruv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
