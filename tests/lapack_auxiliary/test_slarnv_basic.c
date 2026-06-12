/* Tests for slarnv_ */
#include "../test_common.h"

extern void slarnv_(int *idist, int *iseed, int *n, float *x);

static void test_slarnv_exact_branches(void) {
    TEST_SUITE("slarnv_ basic");

    TEST_CASE("idist=1 returns the exact uniform sequence for a fixed seed");
    {
        int idist = 1;
        int n = 3;
        int iseed[4] = {1, 2, 3, 5};
        float x[3] = {0.0F, 0.0F, 0.0F};

        slarnv_(&idist, iseed, &n, x);

        ASSERT_EQ_FLT(x[0], 0.6866396027342354F, 1.0e-6F, "slarnv idist1 first value");
        ASSERT_EQ_FLT(x[1], 0.9104670537402519F, 1.0e-6F, "slarnv idist1 second value");
        ASSERT_EQ_FLT(x[2], 0.7793340567695886F, 1.0e-6F, "slarnv idist1 third value");
        ASSERT_EQ_INT(iseed[0], 3192, "slarnv idist1 seed0");
        ASSERT_EQ_INT(iseed[1], 623, "slarnv idist1 seed1");
        ASSERT_EQ_INT(iseed[2], 3303, "slarnv idist1 seed2");
        ASSERT_EQ_INT(iseed[3], 3073, "slarnv idist1 seed3");
    }

    TEST_CASE("idist=3 applies Box-Muller pairwise");
    {
        int idist = 3;
        int n = 2;
        int iseed[4] = {1, 2, 3, 5};
        float x[2] = {0.0F, 0.0F};

        slarnv_(&idist, iseed, &n, x);

        ASSERT_EQ_FLT(x[0], 0.7334912034072288F, 2.0e-6F, "slarnv idist3 first normal value");
        ASSERT_EQ_FLT(x[1], 0.3064919091102646F, 2.0e-6F, "slarnv idist3 second normal value");
        ASSERT_EQ_INT(iseed[0], 3364, "slarnv idist3 seed0");
        ASSERT_EQ_INT(iseed[1], 2802, "slarnv idist3 seed1");
        ASSERT_EQ_INT(iseed[2], 2391, "slarnv idist3 seed2");
        ASSERT_EQ_INT(iseed[3], 1525, "slarnv idist3 seed3");
    }
}

static void test_slarnv_quick_return(void) {
    TEST_CASE("Quick return when n is zero");
    {
        int idist = 3;
        int n = 0;
        int seed[4] = {7, 11, 13, 15};
        float x[2] = {123.0F, -45.0F};

        slarnv_(&idist, seed, &n, x);

        ASSERT_EQ_INT(seed[0], 7, "slarnv_ quick return leaves seed[0] unchanged");
        ASSERT_EQ_INT(seed[1], 11, "slarnv_ quick return leaves seed[1] unchanged");
        ASSERT_EQ_INT(seed[2], 13, "slarnv_ quick return leaves seed[2] unchanged");
        ASSERT_EQ_INT(seed[3], 15, "slarnv_ quick return leaves seed[3] unchanged");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "slarnv_ quick return leaves output unchanged");
        ASSERT_EQ_FLT(x[1], -45.0F, 0.0F, "slarnv_ quick return leaves trailing output unchanged");
    }
}

int main(void) {
    test_slarnv_exact_branches();
    test_slarnv_quick_return();
    print_test_summary("slarnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
