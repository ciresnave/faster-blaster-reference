/* Deterministic tests for cpmd_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cpmd_basic(void) {
    TEST_SUITE("cpmd_ basic");

    TEST_CASE("Rejects invalid sizes and strides");
    {
        int n = -1;
        int incx = 1;
        int incy = 1;
        int info = 0;
        float _Complex x[3] = {1.0F + (0.0F * _Complex_I), 4.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I)};
        float _Complex y[2] = {0.5F + (0.0F * _Complex_I), 0.0F + (1.0F * _Complex_I)};
        float dist = -1.0F;

        cpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -1, "cpmd_ rejects negative n");

        n = 3;
        incx = 0;
        info = 0;
        cpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -3, "cpmd_ rejects nonpositive incx");

        incx = 1;
        incy = 0;
        info = 0;
        cpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, -5, "cpmd_ rejects nonpositive incy");
    }

    TEST_CASE("Returns zero distance for empty input");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int info = -1;
        float _Complex x[1] = {0.0F};
        float _Complex y[1] = {0.0F};
        float dist = -1.0F;

        cpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "cpmd_ accepts empty input");
        ASSERT_EQ_FLT(dist, 0.0F, 1.0e-6F, "cpmd_ returns zero distance for empty input");
    }

    TEST_CASE("Computes the complex spread estimate from magnitudes");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        int info = -1;
        float _Complex x[3] = {1.0F + (0.0F * _Complex_I), 4.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I)};
        float _Complex y[2] = {0.5F + (0.0F * _Complex_I), 0.0F + (1.0F * _Complex_I)};
        float dist = 0.0F;

        cpmd_(&n, x, &incx, y, &incy, &dist, &info);
        ASSERT_EQ_INT(info, 0, "cpmd_ accepts valid input");
        ASSERT_EQ_FLT(dist, 4.5F, 1.0e-6F, "cpmd_ computes the expected spread estimate");
    }
}

int main(void) {
    test_cpmd_basic();
    print_test_summary("cpmd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
