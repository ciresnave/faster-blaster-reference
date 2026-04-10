/* Tests for clargv_ */
#include "../test_common.h"

extern void clargv_(const int *n, float _Complex *x, const int *incx, float _Complex *y, const int *incy, float *c,
                    float _Complex *s, const int *incc);

static void test_clargv_basic(void) {
    TEST_SUITE("clargv_ basic");

    TEST_CASE("Quick return leaves buffers unchanged");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float _Complex x[1] = {2.0F + (3.0F * _Complex_I)};
        float _Complex y[1] = {4.0F + (5.0F * _Complex_I)};
        float c[1] = {-1.0F};
        float _Complex s[1] = {-2.0F + (-3.0F * _Complex_I)};

        clargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(crealf(x[0]), 2.0F, 1.0e-6F, "clargv quick return x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 3.0F, 1.0e-6F, "clargv quick return x imag");
        ASSERT_EQ_FLT(crealf(y[0]), 4.0F, 1.0e-6F, "clargv quick return y real");
        ASSERT_EQ_FLT(cimagf(y[0]), 5.0F, 1.0e-6F, "clargv quick return y imag");
        ASSERT_EQ_FLT(c[0], -1.0F, 1.0e-6F, "clargv quick return c");
        ASSERT_EQ_FLT(crealf(s[0]), -2.0F, 1.0e-6F, "clargv quick return s real");
        ASSERT_EQ_FLT(cimagf(s[0]), -3.0F, 1.0e-6F, "clargv quick return s imag");
    }

    TEST_CASE("Real-valued complex inputs produce expected rotation");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float _Complex x[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex y[1] = {4.0F + (0.0F * _Complex_I)};
        float c[1] = {0.0F};
        float _Complex s[1] = {0.0F + (0.0F * _Complex_I)};

        clargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "clargv single r real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clargv single r imag");
        ASSERT_EQ_FLT(crealf(y[0]), 4.0F, 1.0e-6F, "clargv single keeps y real");
        ASSERT_EQ_FLT(cimagf(y[0]), 0.0F, 1.0e-6F, "clargv single keeps y imag");
        ASSERT_EQ_FLT(c[0], 0.6F, 1.0e-5F, "clargv single c");
        ASSERT_EQ_FLT(crealf(s[0]), 0.8F, 1.0e-5F, "clargv single s real");
        ASSERT_EQ_FLT(cimagf(s[0]), 0.0F, 1.0e-6F, "clargv single s imag");
    }

    TEST_CASE("Strided rotations update active elements only");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        int incc = 2;
        float _Complex x[4] = {3.0F + (0.0F * _Complex_I), 9.0F + (9.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               8.0F + (8.0F * _Complex_I)};
        float _Complex y[4] = {4.0F + (0.0F * _Complex_I), 7.0F + (7.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                               6.0F + (6.0F * _Complex_I)};
        float c[4] = {-1.0F, 5.0F, -1.0F, 4.0F};
        float _Complex s[4] = {-1.0F + (0.0F * _Complex_I), 3.0F + (3.0F * _Complex_I), -1.0F + (0.0F * _Complex_I),
                               2.0F + (2.0F * _Complex_I)};

        clargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "clargv stride first r real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clargv stride first r imag");
        ASSERT_EQ_FLT(c[0], 0.6F, 1.0e-5F, "clargv stride first c");
        ASSERT_EQ_FLT(crealf(s[0]), 0.8F, 1.0e-5F, "clargv stride first s real");
        ASSERT_EQ_FLT(cimagf(s[0]), 0.0F, 1.0e-6F, "clargv stride first s imag");
        ASSERT_EQ_FLT(crealf(x[2]), 2.0F, 1.0e-5F, "clargv stride second r real");
        ASSERT_EQ_FLT(cimagf(x[2]), 0.0F, 1.0e-6F, "clargv stride second r imag");
        ASSERT_EQ_FLT(c[2], 0.0F, 1.0e-6F, "clargv stride second c");
        ASSERT_EQ_FLT(crealf(s[2]), 1.0F, 1.0e-6F, "clargv stride second s real");
        ASSERT_EQ_FLT(cimagf(s[2]), 0.0F, 1.0e-6F, "clargv stride second s imag");
        ASSERT_EQ_FLT(crealf(x[1]), 9.0F, 1.0e-6F, "clargv stride x padding real");
        ASSERT_EQ_FLT(cimagf(x[1]), 9.0F, 1.0e-6F, "clargv stride x padding imag");
        ASSERT_EQ_FLT(c[1], 5.0F, 1.0e-6F, "clargv stride c padding");
    }
}

int main(void) {
    srand(42);
    test_clargv_basic();
    print_test_summary("clargv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
