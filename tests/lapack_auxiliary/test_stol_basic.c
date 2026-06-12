/* Tests for stol_ */
#include "../test_common.h"

extern void stol_(float *a, float *eps, float *tol);

static void test_stol_basic(void) {
    TEST_SUITE("stol_ basic");

    TEST_CASE("Zero magnitude falls back to epsilon");
    {
        float a = 0.0F;
        float eps = 1.0e-5F;
        float tol = 0.0F;

        stol_(&a, &eps, &tol);

        ASSERT_EQ_FLT(tol, 1.0e-5F, 1.0e-8F, "stol_ zero fallback");
    }

    TEST_CASE("Large magnitude scales tolerance");
    {
        float a = -8.0F;
        float eps = 1.0e-4F;
        float tol = 0.0F;

        stol_(&a, &eps, &tol);

        ASSERT_EQ_FLT(tol, 8.0e-4F, 1.0e-7F, "stol_ scaled tolerance");
    }

    TEST_CASE("Negative epsilon is treated by magnitude");
    {
        float a = 2.0F;
        float eps = -1.0e-3F;
        float tol = 0.0F;

        stol_(&a, &eps, &tol);

        ASSERT_EQ_FLT(tol, 2.0e-3F, 1.0e-7F, "stol_ absolute epsilon");
    }

    TEST_CASE("null inputs leave the output sentinel unchanged");
    {
        float a = 2.0F;
        float eps = 1.0e-3F;
        float tol = 9.0F;

        stol_(NULL, &eps, &tol);
        ASSERT_EQ_FLT(tol, 9.0F, 0.0F, "stol_ null a leaves tol unchanged");

        stol_(&a, NULL, &tol);
        ASSERT_EQ_FLT(tol, 9.0F, 0.0F, "stol_ null eps leaves tol unchanged");
    }
}

int main(void) {
    srand(42);
    test_stol_basic();
    print_test_summary("stol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
