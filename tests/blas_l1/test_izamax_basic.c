/* Individual test for izamax_ (index of max |Re|+|Im| for double complex) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern int izamax_(int *n, const double _Complex *zx, int *incx);

static void test_izamax_basic(void) {
    TEST_SUITE("izamax_ basic");

    {
        TEST_CASE("izamax([(1+0i),(0+5i),(2+2i)]) = 2 (1-based, |0|+|5|=5 largest)");
        int n = 3, incx = 1;
        double _Complex zx[3] = {
            1.0 + 0.0 * _Complex_I,
            0.0 + 5.0 * _Complex_I,
            2.0 + 2.0 * _Complex_I
        };
        int result = izamax_(&n, zx, &incx);
        ASSERT_EQ_INT(result, 2, "izamax([(1+0i),(0+5i),(2+2i)]) == 2");
    }

    {
        TEST_CASE("izamax([(3+4i)]) = 1");
        int n = 1, incx = 1;
        double _Complex zx[1] = {3.0 + 4.0 * _Complex_I};
        int result = izamax_(&n, zx, &incx);
        ASSERT_EQ_INT(result, 1, "izamax([(3+4i)]) == 1");
    }
}

int main(void) {
    srand(42);
    test_izamax_basic();
    print_test_summary("izamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
