/* Additional dedicated tests for classq_. */
#include "../test_common.h"
#include <math.h>

extern void classq_(int *n, float _Complex *x, int *incx, float *scale, float *sumsq);

static float classq_norm(float scale, float sumsq) {
    return scale * sqrtf(sumsq);
}

static void test_classq_basic_v2(void) {
    TEST_SUITE("classq_ basic v2");

    TEST_CASE("Detects invalid zero stride and preserves accumulation");
    {
        int n = 2;
        int incx = 0;
        float _Complex x[2] = {__builtin_complex(3.0F, 4.0F), __builtin_complex(5.0F, 12.0F)};
        float scale = 2.0F;
        float sumsq = 3.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 2.0F, 0.0F, "invalid zero stride preserves scale");
        ASSERT_EQ_FLT(sumsq, 3.0F, 0.0F, "invalid zero stride preserves sumsq");
    }

    TEST_CASE("Offset subset ignores prefixed complex values");
    {
        int n = 2;
        int incx = 1;
        float _Complex x[4] = {__builtin_complex(99.0F, 99.0F), __builtin_complex(3.0F, 4.0F),
                               __builtin_complex(0.0F, 12.0F), __builtin_complex(77.0F, 77.0F)};
        float scale = 0.0F;
        float sumsq = 1.0F;

        classq_(&n, &x[1], &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 12.0F, 1.0e-6F, "offset subset scale");
        ASSERT_EQ_FLT(classq_norm(scale, sumsq), 13.0F, 1.0e-5F, "offset subset norm");
    }
}

int main(void) {
    srand(42);
    test_classq_basic_v2();
    print_test_summary("classq_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
