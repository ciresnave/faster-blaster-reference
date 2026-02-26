/* Tests for classq_ - update sum of squares in scaled form */
#include "../test_common.h"
#include "complex_math_builtins.h"
#include <stdio.h>

extern void classq_(int *n, float _Complex *x, int *incx, float *scale,
                    float *sumsq);

static void test_classq_single_element(void) {
    TEST_SUITE("classq_ single element");
    TEST_CASE("|3+4i|=5: fresh start gives scale=5, sumsq=1");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = { __builtin_complex(3.0f, 4.0f) };  /* |z|=5 */
        float scale = 0.0f, sumsq = 1.0f;
        classq_(&n, x, &incx, &scale, &sumsq);
        ASSERT_EQ_FLT(scale, 5.0f, 1e-5f, "scale = 5");
        ASSERT_EQ_FLT(sumsq, 1.0f, 1e-5f, "sumsq = 1 for single element");
    }
}

static void test_classq_accumulate(void) {
    TEST_SUITE("classq_ accumulate");
    TEST_CASE("|3|=3 and |4|=4: scale*sqrt(sumsq)=5");
    {
        int n = 2, incx = 1;
        float _Complex x[2] = {
            __builtin_complex(3.0f, 0.0f),
            __builtin_complex(4.0f, 0.0f)
        };
        float scale = 0.0f, sumsq = 1.0f;
        classq_(&n, x, &incx, &scale, &sumsq);
        float norm = scale * sqrtf(sumsq);
        ASSERT_EQ_FLT(norm, 5.0f, 1e-5f, "scale*sqrt(sumsq)=5 for (3,4)");
    }
}

static void test_classq_n_zero(void) {
    TEST_SUITE("classq_ n=0");
    TEST_CASE("n=0: scale/sumsq unchanged");
    {
        int n = 0, incx = 1;
        float _Complex x[1] = { __builtin_complex(99.0f, 0.0f) };
        float scale = 2.0f, sumsq = 3.0f;
        classq_(&n, x, &incx, &scale, &sumsq);
        ASSERT_EQ_FLT(scale, 2.0f, 1e-6f, "scale unchanged for n=0");
        ASSERT_EQ_FLT(sumsq, 3.0f, 1e-6f, "sumsq unchanged for n=0");
    }
}

static void test_classq_unit_vector(void) {
    TEST_SUITE("classq_ unit vector");
    TEST_CASE("[1, i, 1]: scale*sqrt(sumsq) = sqrt(3)");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {
            __builtin_complex(1.0f, 0.0f),
            __builtin_complex(0.0f, 1.0f),
            __builtin_complex(1.0f, 0.0f)
        };
        float scale = 0.0f, sumsq = 1.0f;
        classq_(&n, x, &incx, &scale, &sumsq);
        float norm = scale * sqrtf(sumsq);
        ASSERT_EQ_FLT(norm, sqrtf(3.0f), 2e-5f, "norm=sqrt(3) for [1,i,1]");
    }
}

int main(void) {
    srand(42);
    test_classq_single_element();
    test_classq_accumulate();
    test_classq_n_zero();
    test_classq_unit_vector();
    print_test_summary("classq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}