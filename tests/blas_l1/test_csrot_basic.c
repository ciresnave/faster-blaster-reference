/* Focused tests for csrot_ - real plane rotation on complex single vectors */
#include "../test_common.h"

extern void csrot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c,
                   const float *s);

static float _Complex mkc(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_csrot_basic(void) {
    TEST_SUITE("csrot_ basic");

    TEST_CASE("Identity rotation leaves vectors unchanged");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        float _Complex cx[3] = {mkc(1.0F, 2.0F), mkc(3.0F, 4.0F), mkc(5.0F, 6.0F)};
        float _Complex cy[3] = {mkc(7.0F, 8.0F), mkc(9.0F, 10.0F), mkc(11.0F, 12.0F)};
        float c = 1.0F;
        float s = 0.0F;

        csrot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 1.0F, 1.0e-6F, "identity cx[0] real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 2.0F, 1.0e-6F, "identity cx[0] imag");
        ASSERT_EQ_FLT(__real__(cy[2]), 11.0F, 1.0e-6F, "identity cy[2] real");
        ASSERT_EQ_FLT(__imag__(cy[2]), 12.0F, 1.0e-6F, "identity cy[2] imag");
    }

    TEST_CASE("c=0 and s=1 swaps x into y with sign change");
    {
        int n = 2;
        int incx = 1;
        int incy = 1;
        float _Complex cx[2] = {mkc(1.0F, 2.0F), mkc(3.0F, 4.0F)};
        float _Complex cy[2] = {mkc(5.0F, 6.0F), mkc(7.0F, 8.0F)};
        float c = 0.0F;
        float s = 1.0F;

        csrot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 5.0F, 1.0e-6F, "swap cx[0] real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 6.0F, 1.0e-6F, "swap cx[0] imag");
        ASSERT_EQ_FLT(__real__(cy[0]), -1.0F, 1.0e-6F, "swap cy[0] real");
        ASSERT_EQ_FLT(__imag__(cy[0]), -2.0F, 1.0e-6F, "swap cy[0] imag");
        ASSERT_EQ_FLT(__real__(cx[1]), 7.0F, 1.0e-6F, "swap cx[1] real");
        ASSERT_EQ_FLT(__imag__(cx[1]), 8.0F, 1.0e-6F, "swap cx[1] imag");
        ASSERT_EQ_FLT(__real__(cy[1]), -3.0F, 1.0e-6F, "swap cy[1] real");
        ASSERT_EQ_FLT(__imag__(cy[1]), -4.0F, 1.0e-6F, "swap cy[1] imag");
    }

    TEST_CASE("General real Givens rotation preserves complex parts elementwise");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        float _Complex cx[1] = {mkc(2.0F, 1.0F)};
        float _Complex cy[1] = {mkc(1.0F, -1.0F)};
        float c = 0.6F;
        float s = 0.8F;

        csrot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 2.0F, 1.0e-5F, "general cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), -0.2F, 1.0e-5F, "general cx imag");
        ASSERT_EQ_FLT(__real__(cy[0]), -1.0F, 1.0e-5F, "general cy real");
        ASSERT_EQ_FLT(__imag__(cy[0]), -1.4F, 1.0e-5F, "general cy imag");
    }

    TEST_CASE("Non-unit stride leaves gap elements untouched");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        float _Complex cx[3] = {mkc(1.0F, 1.0F), mkc(99.0F, 99.0F), mkc(2.0F, -1.0F)};
        float _Complex cy[3] = {mkc(3.0F, 2.0F), mkc(88.0F, 88.0F), mkc(4.0F, -2.0F)};
        float c = 1.0F;
        float s = 1.0F;

        csrot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 4.0F, 1.0e-6F, "stride cx[0] real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 3.0F, 1.0e-6F, "stride cx[0] imag");
        ASSERT_EQ_FLT(__real__(cy[0]), 2.0F, 1.0e-6F, "stride cy[0] real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 1.0F, 1.0e-6F, "stride cy[0] imag");
        ASSERT_EQ_FLT(__real__(cx[2]), 6.0F, 1.0e-6F, "stride cx[2] real");
        ASSERT_EQ_FLT(__imag__(cx[2]), -3.0F, 1.0e-6F, "stride cx[2] imag");
        ASSERT_EQ_FLT(__real__(cy[2]), 2.0F, 1.0e-6F, "stride cy[2] real");
        ASSERT_EQ_FLT(__imag__(cy[2]), -1.0F, 1.0e-6F, "stride cy[2] imag");
        ASSERT_EQ_FLT(__real__(cx[1]), 99.0F, 1.0e-6F, "gap cx[1] real");
        ASSERT_EQ_FLT(__real__(cy[1]), 88.0F, 1.0e-6F, "gap cy[1] real");
    }

    TEST_CASE("Negative stride follows BLAS starting offsets");
    {
        int n = 2;
        int incx = -1;
        int incy = -1;
        float _Complex cx[2] = {mkc(10.0F, 1.0F), mkc(20.0F, 2.0F)};
        float _Complex cy[2] = {mkc(30.0F, 3.0F), mkc(40.0F, 4.0F)};
        float c = 0.0F;
        float s = 1.0F;

        csrot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[1]), 40.0F, 1.0e-6F, "neg cx[1] real");
        ASSERT_EQ_FLT(__imag__(cx[1]), 4.0F, 1.0e-6F, "neg cx[1] imag");
        ASSERT_EQ_FLT(__real__(cy[1]), -20.0F, 1.0e-6F, "neg cy[1] real");
        ASSERT_EQ_FLT(__imag__(cy[1]), -2.0F, 1.0e-6F, "neg cy[1] imag");
        ASSERT_EQ_FLT(__real__(cx[0]), 30.0F, 1.0e-6F, "neg cx[0] real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 3.0F, 1.0e-6F, "neg cx[0] imag");
        ASSERT_EQ_FLT(__real__(cy[0]), -10.0F, 1.0e-6F, "neg cy[0] real");
        ASSERT_EQ_FLT(__imag__(cy[0]), -1.0F, 1.0e-6F, "neg cy[0] imag");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        float _Complex cx[1] = {mkc(5.0F, 6.0F)};
        float _Complex cy[1] = {mkc(7.0F, 8.0F)};
        float c = 0.0F;
        float s = 1.0F;

        csrot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 5.0F, 1.0e-6F, "n=0 cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 6.0F, 1.0e-6F, "n=0 cx imag");
        ASSERT_EQ_FLT(__real__(cy[0]), 7.0F, 1.0e-6F, "n=0 cy real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 8.0F, 1.0e-6F, "n=0 cy imag");
    }
}

int main(void) {
    srand(42);
    test_csrot_basic();
    print_test_summary("csrot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
