/* Additional dedicated tests for dlassq_. */
#include "../test_common.h"

extern void dlassq_(int *n, double *x, int *incx, double *scale, double *sumsq);

static void test_dlassq_basic_v2(void) {
    TEST_SUITE("dlassq_ basic v2");

    TEST_CASE("Detects invalid zero stride and preserves accumulation");
    {
        int n = 2;
        int incx = 0;
        double x[2] = {3.0, 4.0};
        double scale = 2.0;
        double sumsq = 3.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 2.0, 0.0, "invalid zero stride preserves scale");
        ASSERT_EQ_DBL(sumsq, 3.0, 0.0, "invalid zero stride preserves sumsq");
    }

    TEST_CASE("Offset subset ignores prefixed values");
    {
        int n = 2;
        int incx = 1;
        double x[4] = {99.0, 3.0, 4.0, 77.0};
        double scale = 0.0;
        double sumsq = 1.0;

        dlassq_(&n, &x[1], &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 4.0, 1.0e-12, "offset subset scale");
        ASSERT_EQ_DBL(sumsq, 1.5625, 1.0e-12, "offset subset sumsq");
    }
}

int main(void) {
    srand(42);
    test_dlassq_basic_v2();
    print_test_summary("dlassq_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
