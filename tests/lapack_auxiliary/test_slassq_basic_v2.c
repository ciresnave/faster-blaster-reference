/* Additional dedicated tests for slassq_. */
#include "../test_common.h"

extern void slassq_(int *n, float *x, int *incx, float *scale, float *sumsq);

static void test_slassq_basic_v2(void) {
    TEST_SUITE("slassq_ basic v2");

    TEST_CASE("Detects invalid zero stride and preserves accumulation");
    {
        int n = 2;
        int incx = 0;
        float x[2] = {3.0F, 4.0F};
        float scale = 2.0F;
        float sumsq = 3.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 2.0F, 0.0F, "invalid zero stride preserves scale");
        ASSERT_EQ_FLT(sumsq, 3.0F, 0.0F, "invalid zero stride preserves sumsq");
    }

    TEST_CASE("Offset subset ignores prefixed values");
    {
        int n = 2;
        int incx = 1;
        float x[4] = {99.0F, 3.0F, 4.0F, 77.0F};
        float scale = 0.0F;
        float sumsq = 1.0F;

        slassq_(&n, &x[1], &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 4.0F, 1.0e-6F, "offset subset scale");
        ASSERT_EQ_FLT(sumsq, 1.5625F, 1.0e-6F, "offset subset sumsq");
    }
}

int main(void) {
    srand(42);
    test_slassq_basic_v2();
    print_test_summary("slassq_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
