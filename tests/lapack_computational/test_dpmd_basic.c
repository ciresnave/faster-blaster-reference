/* Deterministic tests for dpmd_. */
#include "../test_common.h"

extern void dpmd_(int *n, double *x, int *incx, double *y, int *incy, double *dist, int *info);

static void test_dpmd_basic(void) {
    TEST_SUITE("dpmd_ basic");

    TEST_CASE("Rejects invalid sizes and strides");
    {
        int n = -1;
        int incx = 1;
        int incy = 1;
        int info = 0;
        double x[3] = {1.0, 4.0, 2.0};
        double y[2] = {0.5, 1.0};
        double dist = -1.0;

        dpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -1, "dpmd_ rejects negative n");

        n = 3;
        incx = 0;
        info = 0;
        dpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -3, "dpmd_ rejects nonpositive incx");

        incx = 1;
        incy = 0;
        info = 0;
        dpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -5, "dpmd_ rejects nonpositive incy");
    }

    TEST_CASE("Returns zero distance for empty input");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int info = -1;
        double x[1] = {0.0};
        double y[1] = {0.0};
        double dist = -1.0;

        dpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "dpmd_ accepts empty input");
        ASSERT_EQ_DBL(dist, 0.0, 1.0e-12, "dpmd_ returns zero distance for empty input");
    }

    TEST_CASE("Computes the Gershgorin spread estimate");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        int info = -1;
        double x[3] = {1.0, 4.0, 2.0};
        double y[2] = {0.5, 1.0};
        double dist = 0.0;

        dpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "dpmd_ accepts valid input");
        ASSERT_EQ_DBL(dist, 4.5, 1.0e-12, "dpmd_ computes the expected spread estimate");
    }
}

int main(void) {
    test_dpmd_basic();
    print_test_summary("dpmd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
