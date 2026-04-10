/* Test for classq_ */
#include "../test_common.h"
#include <math.h>

extern void classq_(int *n, float _Complex *x, int *incx, float *scale,
                    float *sumsq);

static float classq_norm(float scale, float sumsq) {
    return scale * sqrtf(sumsq);
}

static void test_classq_single_element(void) {
    TEST_SUITE("classq_ basic");
    TEST_CASE("Single complex value accumulates real and imaginary parts separately");
    {
        int n = 1;
        int incx = 1;
        float _Complex x[1] = {__builtin_complex(3.0F, 4.0F)};
        float scale = 0.0F;
        float sumsq = 1.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 4.0F, 1.0e-6F, "classq_ single scale");
        ASSERT_EQ_FLT(sumsq, 1.5625F, 1.0e-6F, "classq_ single sumsq");
        ASSERT_EQ_FLT(classq_norm(scale, sumsq), 5.0F, 1.0e-5F, "classq_ single norm");
    }
}

static void test_classq_accumulate(void) {
    TEST_CASE("Accumulate into existing scale and sumsq");
    {
        int n = 2;
        int incx = 1;
        float _Complex x[2] = {__builtin_complex(5.0F, 0.0F), __builtin_complex(0.0F, 12.0F)};
        float scale = 4.0F;
        float sumsq = 1.5625F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 12.0F, 1.0e-6F, "classq_ accumulated scale");
        ASSERT_EQ_FLT(classq_norm(scale, sumsq), 13.928389F, 1.0e-5F, "classq_ accumulated norm");
    }
}

static void test_classq_n_zero(void) {
    TEST_CASE("n equals zero leaves state unchanged");
    {
        int n = 0;
        int incx = 1;
        float _Complex x[1] = {__builtin_complex(99.0F, 0.0F)};
        float scale = 2.0F;
        float sumsq = 3.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 2.0F, 1.0e-6F, "classq_ n=0 scale unchanged");
        ASSERT_EQ_FLT(sumsq, 3.0F, 1.0e-6F, "classq_ n=0 sumsq unchanged");
    }
}

static void test_classq_negative_stride(void) {
    TEST_CASE("Negative stride visits complex values in reverse");
    {
        int n = 2;
        int incx = -1;
        float _Complex x[2] = {__builtin_complex(6.0F, 8.0F), __builtin_complex(10.0F, 0.0F)};
        float scale = 0.0F;
        float sumsq = 1.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(classq_norm(scale, sumsq), sqrtf(200.0F), 1.0e-4F, "classq_ negative stride norm");
    }
}

static void test_classq_scaling(void) {
    TEST_CASE("Large and tiny complex values stay finite");
    {
        int n = 2;
        int incx = 1;
        float _Complex x[2] = {__builtin_complex(1.0e20F, 0.0F), __builtin_complex(0.0F, 1.0e-20F)};
        float scale = 0.0F;
        float sumsq = 1.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isfinite(scale) && isfinite(sumsq), "classq_ scaling stays finite");
        ASSERT_EQ_FLT(classq_norm(scale, sumsq), 1.0e20F, 1.0e-5F, "classq_ scaling norm");
    }
}

static void test_classq_positive_stride(void) {
    TEST_CASE("Positive stride skips interleaved complex values");
    {
        int n = 2;
        int incx = 2;
        float _Complex x[4] = {__builtin_complex(3.0F, 4.0F), __builtin_complex(99.0F, 99.0F),
                               __builtin_complex(0.0F, 12.0F), __builtin_complex(77.0F, 77.0F)};
        float scale = 0.0F;
        float sumsq = 1.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 12.0F, 1.0e-6F, "classq_ strided scale");
        ASSERT_EQ_FLT(classq_norm(scale, sumsq), 13.0F, 1.0e-4F, "classq_ strided norm");
    }
}

static void test_classq_zero_entries_preserve_existing_accumulation(void) {
    TEST_CASE("Zero complex entries do not change an existing accumulation");
    {
        int n = 2;
        int incx = 1;
        float _Complex x[2] = {__builtin_complex(0.0F, 0.0F), __builtin_complex(0.0F, 0.0F)};
        float scale = 5.0F;
        float sumsq = 2.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 5.0F, 1.0e-6F, "classq_ zero scale unchanged");
        ASSERT_EQ_FLT(sumsq, 2.0F, 1.0e-6F, "classq_ zero sumsq unchanged");
    }
}

static void test_classq_nan_propagation(void) {
    TEST_CASE("NaN real or imaginary part propagates through the scaled sum");
    {
        int n = 1;
        int incx = 1;
        float _Complex x[1] = {__builtin_complex(__builtin_nanf(""), 1.0F)};
        float scale = 0.0F;
        float sumsq = 1.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_TRUE(isnan(scale) || isnan(sumsq), "classq_ nan propagation");
    }
}

int main(void) {
    srand(42);
    test_classq_single_element();
    test_classq_accumulate();
    test_classq_n_zero();
    test_classq_negative_stride();
    test_classq_scaling();
    test_classq_positive_stride();
    test_classq_zero_entries_preserve_existing_accumulation();
    test_classq_nan_propagation();
    print_test_summary("classq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
