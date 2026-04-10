/* Test for zlassq_ */
#include "../test_common.h"
#include <math.h>

extern void zlassq_(int *n, double _Complex *x, int *incx, double *scale, double *sumsq);

static double zlassq_norm(double scale, double sumsq) {
    return scale * sqrt(sumsq);
}

static void test_zlassq_basic(void) {
    TEST_SUITE("zlassq_ basic");

    TEST_CASE("Single complex value accumulates real and imaginary parts separately");
    {
        int n = 1;
        int incx = 1;
        double _Complex x[1] = {__builtin_complex(3.0, 4.0)};
        double scale = 0.0;
        double sumsq = 1.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 4.0, 1.0e-12, "zlassq_ single scale");
        ASSERT_EQ_DBL(sumsq, 1.5625, 1.0e-12, "zlassq_ single sumsq");
        ASSERT_EQ_DBL(zlassq_norm(scale, sumsq), 5.0, 1.0e-12, "zlassq_ single norm");
    }

    TEST_CASE("Accumulate into existing scale and sumsq");
    {
        int n = 2;
        int incx = 1;
        double _Complex x[2] = {__builtin_complex(5.0, 0.0), __builtin_complex(0.0, 12.0)};
        double scale = 4.0;
        double sumsq = 1.5625;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 12.0, 1.0e-12, "zlassq_ accumulated scale");
        ASSERT_EQ_DBL(zlassq_norm(scale, sumsq), 13.92838827718412, 1.0e-12, "zlassq_ accumulated norm");
    }

    TEST_CASE("Negative stride");
    {
        int n = 2;
        int incx = -1;
        double _Complex x[2] = {__builtin_complex(6.0, 8.0), __builtin_complex(10.0, 0.0)};
        double scale = 0.0;
        double sumsq = 1.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(zlassq_norm(scale, sumsq), sqrt(200.0), 1.0e-12, "zlassq_ negative stride norm");
    }

    TEST_CASE("Positive stride skips interleaved complex values");
    {
        int n = 2;
        int incx = 2;
        double _Complex x[4] = {__builtin_complex(3.0, 4.0), __builtin_complex(99.0, 99.0),
                                __builtin_complex(0.0, 12.0), __builtin_complex(77.0, 77.0)};
        double scale = 0.0;
        double sumsq = 1.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 12.0, 1.0e-12, "zlassq_ strided scale");
        ASSERT_EQ_DBL(zlassq_norm(scale, sumsq), 13.0, 1.0e-12, "zlassq_ strided norm");
    }

    TEST_CASE("Large and tiny complex values stay finite");
    {
        int n = 2;
        int incx = 1;
        double _Complex x[2] = {__builtin_complex(1.0e200, 0.0), __builtin_complex(0.0, 1.0e-200)};
        double scale = 0.0;
        double sumsq = 1.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isfinite(scale) && isfinite(sumsq), "zlassq_ scaling stays finite");
        ASSERT_EQ_DBL(zlassq_norm(scale, sumsq), 1.0e200, 1.0e-12, "zlassq_ scaling norm");
    }

    TEST_CASE("Zero complex entries do not change an existing accumulation");
    {
        int n = 2;
        int incx = 1;
        double _Complex x[2] = {__builtin_complex(0.0, 0.0), __builtin_complex(0.0, 0.0)};
        double scale = 5.0;
        double sumsq = 2.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 5.0, 1.0e-12, "zlassq_ zero scale unchanged");
        ASSERT_EQ_DBL(sumsq, 2.0, 1.0e-12, "zlassq_ zero sumsq unchanged");
    }

    TEST_CASE("NaN real or imaginary part propagates through the scaled sum");
    {
        int n = 1;
        int incx = 1;
        double _Complex x[1] = {__builtin_complex(__builtin_nan(""), 1.0)};
        double scale = 0.0;
        double sumsq = 1.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isnan(scale) || isnan(sumsq), "zlassq_ nan propagation");
    }

    TEST_CASE("n equals zero leaves state unchanged");
    {
        int n = 0;
        int incx = 1;
        double _Complex x[1] = {__builtin_complex(9.0, 0.0)};
        double scale = 2.0;
        double sumsq = 3.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 2.0, 1.0e-12, "zlassq_ n=0 scale unchanged");
        ASSERT_EQ_DBL(sumsq, 3.0, 1.0e-12, "zlassq_ n=0 sumsq unchanged");
    }
}

int main(void) {
    srand(42);
    test_zlassq_basic();
    print_test_summary("zlassq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
