/* Tests for dlarnv_ */
#include "../test_common.h"

extern void dlarnv_(int *idist, int *iseed, int *n, double *x);

static void test_dlarnv_exact_branches(void) {
    TEST_SUITE("dlarnv_ basic");

    TEST_CASE("idist=2 returns the exact signed-uniform sequence");
    {
        int idist = 2;
        int n = 3;
        int iseed[4] = {1, 2, 3, 5};
        double x[3] = {0.0, 0.0, 0.0};

        dlarnv_(&idist, iseed, &n, x);

        ASSERT_EQ_DBL(x[0], 0.3732792054684708, 1.0e-15, "dlarnv idist2 first value");
        ASSERT_EQ_DBL(x[1], 0.8209341074805039, 1.0e-15, "dlarnv idist2 second value");
        ASSERT_EQ_DBL(x[2], 0.5586681135391771, 1.0e-15, "dlarnv idist2 third value");
        ASSERT_EQ_INT(iseed[0], 3192, "dlarnv idist2 seed0");
        ASSERT_EQ_INT(iseed[1], 623, "dlarnv idist2 seed1");
        ASSERT_EQ_INT(iseed[2], 3303, "dlarnv idist2 seed2");
        ASSERT_EQ_INT(iseed[3], 3073, "dlarnv idist2 seed3");
    }

    TEST_CASE("idist=3 applies Box-Muller pairwise");
    {
        int idist = 3;
        int n = 2;
        int iseed[4] = {1, 2, 3, 5};
        double x[2] = {0.0, 0.0};

        dlarnv_(&idist, iseed, &n, x);

        ASSERT_EQ_DBL(x[0], 0.7334912034072288, 1.0e-12, "dlarnv idist3 first normal value");
        ASSERT_EQ_DBL(x[1], 0.3064919091102646, 1.0e-12, "dlarnv idist3 second normal value");
        ASSERT_EQ_INT(iseed[0], 3364, "dlarnv idist3 seed0");
        ASSERT_EQ_INT(iseed[1], 2802, "dlarnv idist3 seed1");
        ASSERT_EQ_INT(iseed[2], 2391, "dlarnv idist3 seed2");
        ASSERT_EQ_INT(iseed[3], 1525, "dlarnv idist3 seed3");
    }
}

static void test_dlarnv_quick_return(void) {
    TEST_CASE("Quick return when n is zero");
    {
        int idist = 3;
        int n = 0;
        int seed[4] = {5, 7, 9, 11};
        double x[2] = {12.0, -8.0};

        dlarnv_(&idist, seed, &n, x);

        ASSERT_EQ_INT(seed[0], 5, "dlarnv_ quick return leaves seed[0] unchanged");
        ASSERT_EQ_INT(seed[1], 7, "dlarnv_ quick return leaves seed[1] unchanged");
        ASSERT_EQ_INT(seed[2], 9, "dlarnv_ quick return leaves seed[2] unchanged");
        ASSERT_EQ_INT(seed[3], 11, "dlarnv_ quick return leaves seed[3] unchanged");
        ASSERT_EQ_DBL(x[0], 12.0, 0.0, "dlarnv_ quick return leaves output unchanged");
        ASSERT_EQ_DBL(x[1], -8.0, 0.0, "dlarnv_ quick return leaves trailing output unchanged");
    }
}

int main(void) {
    test_dlarnv_exact_branches();
    test_dlarnv_quick_return();
    print_test_summary("dlarnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
