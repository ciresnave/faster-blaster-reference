/* Additional dedicated tests for zlassq_. */
#include "../test_common.h"
#include <math.h>

extern void zlassq_(int *n, double _Complex *x, int *incx, double *scale, double *sumsq);

static double zlassq_norm(double scale, double sumsq) {
    return scale * sqrt(sumsq);
}

static void test_zlassq_basic_v2(void) {
    TEST_SUITE("zlassq_ basic v2");

    TEST_CASE("Detects invalid zero stride and preserves accumulation");
    {
        int n = 2;
        int incx = 0;
        double _Complex x[2] = {__builtin_complex(3.0, 4.0), __builtin_complex(5.0, 12.0)};
        double scale = 2.0;
        double sumsq = 3.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 2.0, 0.0, "invalid zero stride preserves scale");
        ASSERT_EQ_DBL(sumsq, 3.0, 0.0, "invalid zero stride preserves sumsq");
    }

    TEST_CASE("Offset subset ignores prefixed complex values");
    {
        int n = 2;
        int incx = 1;
        double _Complex x[4] = {__builtin_complex(99.0, 99.0), __builtin_complex(3.0, 4.0),
                                __builtin_complex(0.0, 12.0), __builtin_complex(77.0, 77.0)};
        double scale = 0.0;
        double sumsq = 1.0;

        zlassq_(&n, &x[1], &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 12.0, 1.0e-12, "offset subset scale");
        ASSERT_EQ_DBL(zlassq_norm(scale, sumsq), 13.0, 1.0e-12, "offset subset norm");
    }
}

int main(void) {
    srand(42);
    test_zlassq_basic_v2();
    print_test_summary("zlassq_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
