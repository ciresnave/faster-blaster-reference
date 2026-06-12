#include "../test_common.h"

extern void cblas_saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy);

static void test_cblas_saxpby_basic(void) {
    TEST_SUITE("cblas_saxpby basic");

    TEST_CASE("unit stride blend");
    {
        float x[] = {1.0F, -2.0F, 3.0F, -4.0F};
        float y[] = {5.0F, 6.0F, 7.0F, 8.0F};
        float expected[] = {4.0F, 0.0F, 8.0F, -2.0F};

        cblas_saxpby(4, 1.5F, x, 1, 0.5F, y, 1);
        ASSERT_TRUE(compare_float_array(y, expected, 4, 1.0E-6F), "cblas_saxpby unit stride");
    }

    TEST_CASE("updates only embedded subset");
    {
        float x[] = {99.0F, 1.0F, 77.0F, -2.0F, 55.0F};
        float y[] = {88.0F, 4.0F, 66.0F, -1.0F, 44.0F};
        float expected[] = {88.0F, 0.5F, 66.0F, 0.75F, 44.0F};

        cblas_saxpby(2, -0.5F, &x[1], 2, 0.25F, &y[1], 2);
        ASSERT_TRUE(compare_float_array(y, expected, 5, 1.0E-6F), "cblas_saxpby subset window");
    }

    TEST_CASE("beta-only scaling with alpha zero");
    {
        float x[] = {1.0F, 2.0F, 3.0F};
        float y[] = {10.0F, -20.0F, 30.0F};
        float expected[] = {-5.0F, 10.0F, -15.0F};

        cblas_saxpby(3, 0.0F, x, 1, -0.5F, y, 1);
        ASSERT_TRUE(compare_float_array(y, expected, 3, 1.0E-6F), "cblas_saxpby beta-only path");
    }

    TEST_CASE("special IEEE values propagate when beta is zero");
    {
        float x[] = {(float)NAN, (float)INFINITY, (float)-INFINITY, FLT_TRUE_MIN};
        float y[] = {1.0F, -2.0F, 3.0F, -0.0F};
        float expected[] = {(float)NAN, (float)INFINITY, (float)-INFINITY, FLT_TRUE_MIN};

        cblas_saxpby(4, 1.0F, x, 1, 0.0F, y, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 4, 0.0F), "cblas_saxpby IEEE propagation");
    }

    TEST_CASE("zero length quick return leaves y unchanged");
    {
        float x[] = {9.0F};
        float y[] = {NAN, -0.0F, INFINITY};
        float expected[] = {NAN, -0.0F, INFINITY};

        cblas_saxpby(0, 1.5F, x, 1, -2.0F, y, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "cblas_saxpby quick return");
    }

    TEST_CASE("negative increments walk backward");
    {
        float x[] = {1.0F, 2.0F, 3.0F};
        float y[] = {10.0F, 20.0F, 30.0F};
        float expected[] = {12.0F, 24.0F, 36.0F};

        cblas_saxpby(3, 2.0F, x, -1, 1.0F, y, -1);
        ASSERT_TRUE(compare_float_array(y, expected, 3, 1.0E-6F), "cblas_saxpby negative increments");
    }
}

int main(void) {
    srand(42);
    test_cblas_saxpby_basic();
    print_test_summary("cblas_saxpby");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}