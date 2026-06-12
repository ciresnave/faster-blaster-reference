/* Tests for zlarnv_ */
#include "../test_common.h"

extern void zlarnv_(int *idist, int *iseed, int *n, double _Complex *x);

static void test_zlarnv_unit_circle_exact(void) {
    TEST_SUITE("zlarnv_ basic");
    TEST_CASE("Generates the exact unit-circle sequence for a fixed seed");
    {
        int idist = 5;
        int n = 3;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex x[3] = {cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};

        zlarnv_(&idist, iseed, &n, x);

        ASSERT_EQ_DBL(creal(x[0]), 0.845896717041665, 1.0e-12, "zlarnv first real");
        ASSERT_EQ_DBL(cimag(x[0]), -0.5333467390901844, 1.0e-12, "zlarnv first imag");
        ASSERT_EQ_DBL(creal(x[1]), 0.4340396244648356, 1.0e-12, "zlarnv second real");
        ASSERT_EQ_DBL(cimag(x[1]), -0.9008937808612203, 1.0e-12, "zlarnv second imag");
        ASSERT_EQ_DBL(creal(x[2]), -0.869409236527984, 1.0e-12, "zlarnv third real");
        ASSERT_EQ_DBL(cimag(x[2]), -0.49409268304623577, 1.0e-12, "zlarnv third imag");
        ASSERT_EQ_INT(iseed[0], 2384, "zlarnv seed0");
        ASSERT_EQ_INT(iseed[1], 3667, "zlarnv seed1");
        ASSERT_EQ_INT(iseed[2], 635, "zlarnv seed2");
        ASSERT_EQ_INT(iseed[3], 1229, "zlarnv seed3");
    }
}

static void test_zlarnv_quick_return(void) {
    TEST_CASE("Quick return when n is zero");
    {
        int idist = 4;
        int n = 0;
        int seed[4] = {4, 8, 12, 15};
        double _Complex x[2] = {cset(3.0, -1.0), cset(-2.0, 6.0)};

        zlarnv_(&idist, seed, &n, x);

        ASSERT_EQ_INT(seed[0], 4, "zlarnv_ quick return leaves seed[0] unchanged");
        ASSERT_EQ_INT(seed[1], 8, "zlarnv_ quick return leaves seed[1] unchanged");
        ASSERT_EQ_INT(seed[2], 12, "zlarnv_ quick return leaves seed[2] unchanged");
        ASSERT_EQ_INT(seed[3], 15, "zlarnv_ quick return leaves seed[3] unchanged");
        ASSERT_EQ_DBL(cabs(x[0] - cset(3.0, -1.0)), 0.0, 0.0, "zlarnv_ quick return leaves output unchanged");
        ASSERT_EQ_DBL(cabs(x[1] - cset(-2.0, 6.0)), 0.0, 0.0, "zlarnv_ quick return leaves trailing output unchanged");
    }
}

int main(void) {
    test_zlarnv_unit_circle_exact();
    test_zlarnv_quick_return();
    print_test_summary("zlarnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
