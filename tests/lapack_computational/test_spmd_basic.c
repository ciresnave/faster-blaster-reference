/* Deterministic tests for spmd_. */
#include "../test_common.h"

extern void spmd_(int *n, float *x, int *incx, float *y, int *incy, float *dist, int *info);

static void test_spmd_basic(void) {
    TEST_SUITE("spmd_ basic");

    TEST_CASE("Rejects invalid sizes and strides");
    {
        int n = -1;
        int incx = 1;
        int incy = 1;
        int info = 0;
        float x[3] = {1.0F, 4.0F, 2.0F};
        float y[2] = {0.5F, 1.0F};
        float dist = -1.0F;

        spmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -1, "spmd_ rejects negative n");

        n = 3;
        incx = 0;
        info = 0;
        spmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -3, "spmd_ rejects nonpositive incx");

        incx = 1;
        incy = 0;
        info = 0;
        spmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -5, "spmd_ rejects nonpositive incy");
    }

    TEST_CASE("Returns zero distance for empty input");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int info = -1;
        float x[1] = {0.0F};
        float y[1] = {0.0F};
        float dist = -1.0F;

        spmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "spmd_ accepts empty input");
        ASSERT_EQ_FLT(dist, 0.0F, 1.0e-6F, "spmd_ returns zero distance for empty input");
    }

    TEST_CASE("Computes the Gershgorin spread estimate");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        int info = -1;
        float x[3] = {1.0F, 4.0F, 2.0F};
        float y[2] = {0.5F, 1.0F};
        float dist = 0.0F;

        spmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "spmd_ accepts valid input");
        ASSERT_EQ_FLT(dist, 4.5F, 1.0e-6F, "spmd_ computes the expected spread estimate");
    }
}

int main(void) {
    test_spmd_basic();
    print_test_summary("spmd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
