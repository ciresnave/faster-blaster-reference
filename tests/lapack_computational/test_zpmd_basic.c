/* Deterministic tests for zpmd_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zpmd_basic(void) {
    TEST_SUITE("zpmd_ basic");

    TEST_CASE("Rejects invalid sizes and strides");
    {
        int n = -1;
        int incx = 1;
        int incy = 1;
        int info = 0;
        double _Complex x[3] = {1.0 + (0.0 * _Complex_I), 4.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I)};
        double _Complex y[2] = {0.5 + (0.0 * _Complex_I), 0.0 + (1.0 * _Complex_I)};
        double dist = -1.0;

        zpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -1, "zpmd_ rejects negative n");

        n = 3;
        incx = 0;
        info = 0;
        zpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -3, "zpmd_ rejects nonpositive incx");

        incx = 1;
        incy = 0;
        info = 0;
        zpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -5, "zpmd_ rejects nonpositive incy");
    }

    TEST_CASE("Returns zero distance for empty input");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int info = -1;
        double _Complex x[1] = {0.0};
        double _Complex y[1] = {0.0};
        double dist = -1.0;

        zpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "zpmd_ accepts empty input");
        ASSERT_EQ_DBL(dist, 0.0, 1.0e-12, "zpmd_ returns zero distance for empty input");
    }

    TEST_CASE("Computes the complex spread estimate from magnitudes");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        int info = -1;
        double _Complex x[3] = {1.0 + (0.0 * _Complex_I), 4.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I)};
        double _Complex y[2] = {0.5 + (0.0 * _Complex_I), 0.0 + (1.0 * _Complex_I)};
        double dist = 0.0;

        zpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "zpmd_ accepts valid input");
        ASSERT_EQ_DBL(dist, 4.5, 1.0e-12, "zpmd_ computes the expected spread estimate");
    }
}

int main(void) {
    test_zpmd_basic();
    print_test_summary("zpmd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
