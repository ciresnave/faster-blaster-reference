/* Tests for zlarnd_ */
#include "../test_common.h"

extern double _Complex zlarnd_(int *idist, int *iseed);

static void test_zlarnd_basic(void) {
    TEST_SUITE("zlarnd_ basic");

    TEST_CASE("Matches the uniform (0,1) complex branch");
    {
        int idist = 1;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex z = zlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(creal(z), 0.686639602734235, 1.0e-15, "zlarnd idist1 real");
        ASSERT_EQ_DBL(cimag(z), 0.910467053740252, 1.0e-15, "zlarnd idist1 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "zlarnd idist1 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "zlarnd idist1 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "zlarnd idist1 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "zlarnd idist1 seed3");
    }

    TEST_CASE("Matches the uniform (-1,1) complex branch");
    {
        int idist = 2;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex z = zlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(creal(z), 0.373279205468470, 1.0e-15, "zlarnd idist2 real");
        ASSERT_EQ_DBL(cimag(z), 0.820934107480504, 1.0e-15, "zlarnd idist2 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "zlarnd idist2 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "zlarnd idist2 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "zlarnd idist2 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "zlarnd idist2 seed3");
    }

    TEST_CASE("Matches the normal (0,1) complex branch");
    {
        int idist = 3;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex z = zlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(creal(z), 0.733491203407230, 1.0e-12, "zlarnd idist3 real");
        ASSERT_EQ_DBL(cimag(z), -0.462473885531478, 1.0e-12, "zlarnd idist3 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "zlarnd idist3 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "zlarnd idist3 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "zlarnd idist3 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "zlarnd idist3 seed3");
    }

    TEST_CASE("Matches the unit-disk branch");
    {
        int idist = 4;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex z = zlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(creal(z), 0.700941483786210, 1.0e-12, "zlarnd idist4 real");
        ASSERT_EQ_DBL(cimag(z), -0.441950946420325, 1.0e-12, "zlarnd idist4 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "zlarnd idist4 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "zlarnd idist4 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "zlarnd idist4 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "zlarnd idist4 seed3");
    }

    TEST_CASE("Matches the unit-circle branch");
    {
        int idist = 5;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex z = zlarnd_(&idist, iseed);

        ASSERT_EQ_DBL(creal(z), 0.845896717041665, 1.0e-12, "zlarnd idist5 real");
        ASSERT_EQ_DBL(cimag(z), -0.533346739090184, 1.0e-12, "zlarnd idist5 imag");
        ASSERT_EQ_INT(iseed[0], 3729, "zlarnd idist5 seed0");
        ASSERT_EQ_INT(iseed[1], 1118, "zlarnd idist5 seed1");
        ASSERT_EQ_INT(iseed[2], 1726, "zlarnd idist5 seed2");
        ASSERT_EQ_INT(iseed[3], 1629, "zlarnd idist5 seed3");
    }
}

int main(void) {
    test_zlarnd_basic();
    print_test_summary("zlarnd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}