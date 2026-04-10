/* Test for dlassq_ */
#include "../test_common.h"
#include <math.h>

extern void dlassq_(int *n, double *x, int *incx, double *scale, double *sumsq);

static double dlassq_norm(double scale, double sumsq) {
    return scale * sqrt(sumsq);
}

static void test_dlassq_basic(void) {
    TEST_SUITE("dlassq_ basic");

    TEST_CASE("Fresh accumulation");
    {
        int n = 2;
        int incx = 1;
        double x[2] = {3.0, 4.0};
        double scale = 0.0;
        double sumsq = 1.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 4.0, 1.0e-12, "dlassq_ fresh scale");
        ASSERT_EQ_DBL(sumsq, 1.5625, 1.0e-12, "dlassq_ fresh sumsq");
        ASSERT_EQ_DBL(dlassq_norm(scale, sumsq), 5.0, 1.0e-12, "dlassq_ fresh norm");
    }

    TEST_CASE("Accumulate into existing scale and sumsq");
    {
        int n = 2;
        int incx = 1;
        double x[2] = {5.0, 12.0};
        double scale = 4.0;
        double sumsq = 1.5625;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 12.0, 1.0e-12, "dlassq_ accumulated scale");
        ASSERT_EQ_DBL(dlassq_norm(scale, sumsq), 13.92838827718412, 1.0e-12, "dlassq_ accumulated norm");
    }

    TEST_CASE("Negative stride");
    {
        int n = 2;
        int incx = -1;
        double x[2] = {6.0, 8.0};
        double scale = 0.0;
        double sumsq = 1.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(dlassq_norm(scale, sumsq), 10.0, 1.0e-12, "dlassq_ negative stride norm");
    }

    TEST_CASE("Positive stride skips interleaved values");
    {
        int n = 2;
        int incx = 2;
        double x[4] = {3.0, 99.0, 4.0, 77.0};
        double scale = 0.0;
        double sumsq = 1.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 4.0, 1.0e-12, "dlassq_ strided scale");
        ASSERT_EQ_DBL(dlassq_norm(scale, sumsq), 5.0, 1.0e-12, "dlassq_ strided norm");
    }

    TEST_CASE("Large and tiny values stay finite");
    {
        int n = 2;
        int incx = 1;
        double x[2] = {1.0e300, 1.0e-300};
        double scale = 0.0;
        double sumsq = 1.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isfinite(scale) && isfinite(sumsq), "dlassq_ scaling stays finite");
        ASSERT_EQ_DBL(dlassq_norm(scale, sumsq), 1.0e300, 1.0e-12, "dlassq_ scaling norm");
    }

    TEST_CASE("Zero entries do not change an existing accumulation");
    {
        int n = 2;
        int incx = 1;
        double x[2] = {0.0, 0.0};
        double scale = 5.0;
        double sumsq = 2.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 5.0, 1.0e-12, "dlassq_ zero scale unchanged");
        ASSERT_EQ_DBL(sumsq, 2.0, 1.0e-12, "dlassq_ zero sumsq unchanged");
    }

    TEST_CASE("NaN input propagates through the scaled sum");
    {
        int n = 2;
        int incx = 1;
        double x[2] = {NAN, 1.0};
        double scale = 0.0;
        double sumsq = 1.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isnan(scale) || isnan(sumsq), "dlassq_ nan propagation");
    }

    TEST_CASE("n equals zero leaves state unchanged");
    {
        int n = 0;
        int incx = 1;
        double x[1] = {9.0};
        double scale = 2.0;
        double sumsq = 3.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 2.0, 1.0e-12, "dlassq_ n=0 scale unchanged");
        ASSERT_EQ_DBL(sumsq, 3.0, 1.0e-12, "dlassq_ n=0 sumsq unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlassq_basic();
    print_test_summary("dlassq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
