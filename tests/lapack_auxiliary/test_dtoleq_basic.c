/* Tests for dtoleq_ */
#include "../test_common.h"

extern void dtoleq_(double *a, double *b, double *eps, int *result);

static void test_dtoleq_basic(void) {
    TEST_SUITE("dtoleq_ basic");

    TEST_CASE("Exact equality passes with zero epsilon");
    {
        double a = 0.0;
        double b = 0.0;
        double eps = 0.0;
        int result = 0;

        dtoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 1, "dtoleq_ exact equality");
    }

    TEST_CASE("Negative epsilon uses magnitude with unit floor");
    {
        double a = 0.25;
        double b = 0.2505;
        double eps = -1.0e-3;
        int result = 0;

        dtoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 1, "dtoleq_ absolute epsilon");
    }

    TEST_CASE("Differences beyond tolerance fail");
    {
        double a = 2000.0;
        double b = 2003.0;
        double eps = 1.0e-3;
        int result = 1;

        dtoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 0, "dtoleq_ rejection case");
    }

    TEST_CASE("difference exactly on the tolerance boundary still passes");
    {
        double a = 2.0;
        double b = 2.2;
        double eps = 0.1;
        int result = 0;

        dtoleq_(&a, &b, &eps, &result);

        ASSERT_EQ_INT(result, 1, "dtoleq_ boundary acceptance");
    }

    TEST_CASE("null inputs leave the result sentinel unchanged");
    {
        double a = 1.0;
        double b = 1.0;
        double eps = 1.0e-3;
        int result = -7;

        dtoleq_(NULL, &b, &eps, &result);
        ASSERT_EQ_INT(result, -7, "dtoleq_ null a leaves result unchanged");

        dtoleq_(&a, NULL, &eps, &result);
        ASSERT_EQ_INT(result, -7, "dtoleq_ null b leaves result unchanged");

        dtoleq_(&a, &b, NULL, &result);
        ASSERT_EQ_INT(result, -7, "dtoleq_ null eps leaves result unchanged");
    }
}

int main(void) {
    srand(42);
    test_dtoleq_basic();
    print_test_summary("dtoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
