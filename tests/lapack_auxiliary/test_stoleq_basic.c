/* Tests for stoleq_ */
#include "../test_common.h"

extern void stoleq_(float *a, float *b, float *eps, int *result);

static void test_stoleq_basic(void) {
    TEST_SUITE("stoleq_ basic");

    TEST_CASE("Exact equality passes with zero epsilon");
    {
        float a = 0.0F;
        float b = 0.0F;
        float eps = 0.0F;
        int result = 0;

        stoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 1, "stoleq_ exact equality");
    }

    TEST_CASE("Negative epsilon uses magnitude with unit floor");
    {
        float a = 0.25F;
        float b = 0.2505F;
        float eps = -1.0e-3F;
        int result = 0;

        stoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 1, "stoleq_ absolute epsilon");
    }

    TEST_CASE("Differences beyond tolerance fail");
    {
        float a = 2000.0F;
        float b = 2003.0F;
        float eps = 1.0e-3F;
        int result = 1;

        stoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 0, "stoleq_ rejection case");
    }

    TEST_CASE("difference exactly on the tolerance boundary still passes");
    {
        float a = 2.0F;
        float b = 2.2F;
        float eps = 0.1F;
        int result = 0;

        stoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 1, "stoleq_ boundary acceptance");
    }

    TEST_CASE("null inputs leave the result sentinel unchanged");
    {
        float a = 1.0F;
        float b = 1.0F;
        float eps = 1.0e-3F;
        int result = -7;

        stoleq_(NULL, &b, &eps, &result);
        ASSERT_EQ_INT(result, -7, "stoleq_ null a leaves result unchanged");

        stoleq_(&a, NULL, &eps, &result);
        ASSERT_EQ_INT(result, -7, "stoleq_ null b leaves result unchanged");

        stoleq_(&a, &b, NULL, &result);
        ASSERT_EQ_INT(result, -7, "stoleq_ null eps leaves result unchanged");
    }
}

int main(void) {
    srand(42);
    test_stoleq_basic();
    print_test_summary("stoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
