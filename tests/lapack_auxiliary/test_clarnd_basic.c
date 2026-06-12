/* Tests for clarnd_ */
#include "../test_common.h"

extern float _Complex clarnd_(int *idist, int *iseed);

static void test_clarnd_basic(void) {
    TEST_SUITE("clarnd_ basic");

    TEST_CASE("Matches the uniform (0,1) complex branch");
    {
        int idist = 1;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex z = clarnd_(&idist, iseed);

        ASSERT_EQ_FLT(crealf(z), 0.686639602734235F, 1.0e-6F, "clarnd idist1 real");
        ASSERT_EQ_FLT(cimagf(z), 0.910467053740252F, 1.0e-6F, "clarnd idist1 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "clarnd idist1 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "clarnd idist1 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "clarnd idist1 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "clarnd idist1 seed3");
    }

    TEST_CASE("Matches the uniform (-1,1) complex branch");
    {
        int idist = 2;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex z = clarnd_(&idist, iseed);

        ASSERT_EQ_FLT(crealf(z), 0.373279205468470F, 1.0e-6F, "clarnd idist2 real");
        ASSERT_EQ_FLT(cimagf(z), 0.820934107480504F, 1.0e-6F, "clarnd idist2 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "clarnd idist2 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "clarnd idist2 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "clarnd idist2 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "clarnd idist2 seed3");
    }

    TEST_CASE("Matches the normal (0,1) complex branch");
    {
        int idist = 3;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex z = clarnd_(&idist, iseed);

        ASSERT_EQ_FLT(crealf(z), 0.733491203407230F, 2.0e-6F, "clarnd idist3 real");
        ASSERT_EQ_FLT(cimagf(z), -0.462473885531478F, 2.0e-6F, "clarnd idist3 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "clarnd idist3 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "clarnd idist3 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "clarnd idist3 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "clarnd idist3 seed3");
    }

    TEST_CASE("Matches the unit-disk branch");
    {
        int idist = 4;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex z = clarnd_(&idist, iseed);

        ASSERT_EQ_FLT(crealf(z), 0.700941483786210F, 2.0e-6F, "clarnd idist4 real");
        ASSERT_EQ_FLT(cimagf(z), -0.441950946420325F, 2.0e-6F, "clarnd idist4 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "clarnd idist4 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "clarnd idist4 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "clarnd idist4 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "clarnd idist4 seed3");
    }

    TEST_CASE("Matches the unit-circle branch");
    {
        int idist = 5;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex z = clarnd_(&idist, iseed);

        ASSERT_EQ_FLT(crealf(z), 0.845896717041665F, 2.0e-6F, "clarnd idist5 real");
        ASSERT_EQ_FLT(cimagf(z), -0.533346739090184F, 2.0e-6F, "clarnd idist5 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "clarnd idist5 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "clarnd idist5 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "clarnd idist5 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "clarnd idist5 seed3");
    }
}

int main(void) {
    test_clarnd_basic();
    print_test_summary("clarnd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}