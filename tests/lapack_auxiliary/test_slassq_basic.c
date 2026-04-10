/* Test for slassq_ */
#include "../test_common.h"
#include <math.h>

extern void slassq_(int *n, float *x, int *incx, float *scale, float *sumsq);

static float slassq_norm(float scale, float sumsq) {
    return scale * sqrtf(sumsq);
}

static void test_slassq_basic(void) {
    TEST_SUITE("slassq_ basic");

    TEST_CASE("Fresh accumulation");
    {
        int n = 2;
        int incx = 1;
        float x[2] = {3.0F, 4.0F};
        float scale = 0.0F;
        float sumsq = 1.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 4.0F, 1.0e-6F, "slassq_ fresh scale");
        ASSERT_EQ_FLT(sumsq, 1.5625F, 1.0e-6F, "slassq_ fresh sumsq");
        ASSERT_EQ_FLT(slassq_norm(scale, sumsq), 5.0F, 1.0e-5F, "slassq_ fresh norm");
    }

    TEST_CASE("Accumulate into existing scale and sumsq");
    {
        int n = 2;
        int incx = 1;
        float x[2] = {5.0F, 12.0F};
        float scale = 4.0F;
        float sumsq = 1.5625F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 12.0F, 1.0e-5F, "slassq_ accumulated scale");
        ASSERT_EQ_FLT(slassq_norm(scale, sumsq), 13.928389F, 1.0e-5F, "slassq_ accumulated norm");
    }

    TEST_CASE("Negative stride");
    {
        int n = 2;
        int incx = -1;
        float x[2] = {6.0F, 8.0F};
        float scale = 0.0F;
        float sumsq = 1.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(slassq_norm(scale, sumsq), 10.0F, 1.0e-5F, "slassq_ negative stride norm");
    }

    TEST_CASE("Positive stride skips interleaved values");
    {
        int n = 2;
        int incx = 2;
        float x[4] = {3.0F, 99.0F, 4.0F, 77.0F};
        float scale = 0.0F;
        float sumsq = 1.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 4.0F, 1.0e-6F, "slassq_ strided scale");
        ASSERT_EQ_FLT(slassq_norm(scale, sumsq), 5.0F, 1.0e-5F, "slassq_ strided norm");
    }

    TEST_CASE("Large and tiny values stay finite");
    {
        int n = 2;
        int incx = 1;
        float x[2] = {1.0e30F, 1.0e-30F};
        float scale = 0.0F;
        float sumsq = 1.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isfinite(scale) && isfinite(sumsq), "slassq_ scaling stays finite");
        ASSERT_EQ_FLT(slassq_norm(scale, sumsq), 1.0e30F, 1.0e-5F, "slassq_ scaling norm");
    }

    TEST_CASE("Zero entries do not change an existing accumulation");
    {
        int n = 2;
        int incx = 1;
        float x[2] = {0.0F, 0.0F};
        float scale = 5.0F;
        float sumsq = 2.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 5.0F, 1.0e-6F, "slassq_ zero scale unchanged");
        ASSERT_EQ_FLT(sumsq, 2.0F, 1.0e-6F, "slassq_ zero sumsq unchanged");
    }

    TEST_CASE("NaN input propagates through the scaled sum");
    {
        int n = 2;
        int incx = 1;
        float x[2] = {NAN, 1.0F};
        float scale = 0.0F;
        float sumsq = 1.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isnan(scale) || isnan(sumsq), "slassq_ nan propagation");
    }

    TEST_CASE("n equals zero leaves state unchanged");
    {
        int n = 0;
        int incx = 1;
        float x[1] = {9.0F};
        float scale = 2.0F;
        float sumsq = 3.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 2.0F, 1.0e-6F, "slassq_ n=0 scale unchanged");
        ASSERT_EQ_FLT(sumsq, 3.0F, 1.0e-6F, "slassq_ n=0 sumsq unchanged");
    }
}

int main(void) {
    srand(42);
    test_slassq_basic();
    print_test_summary("slassq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
