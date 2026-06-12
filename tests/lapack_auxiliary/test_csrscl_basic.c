/* Deterministic tests for csrscl_. */
#include "../test_common.h"

extern void csrscl_(int *n, float *alpha, float _Complex *x, int *incx);

static void test_csrscl_basic(void) {
    TEST_SUITE("csrscl_ basic");

    TEST_CASE("Rescales a contiguous complex float vector");
    {
        int n = 2;
        float alpha = 2.0F;
        float _Complex x[2] = {csetf(2.0F, -4.0F), csetf(6.0F, 8.0F)};
        int incx = 1;

        csrscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0e-5F, "csrscl_ scales real part of x(1)");
        ASSERT_EQ_FLT(cimagf(x[0]), -2.0F, 1.0e-5F, "csrscl_ scales imag part of x(1)");
        ASSERT_EQ_FLT(crealf(x[1]), 3.0F, 1.0e-5F, "csrscl_ scales real part of x(2)");
        ASSERT_EQ_FLT(cimagf(x[1]), 4.0F, 1.0e-5F, "csrscl_ scales imag part of x(2)");
    }

    TEST_CASE("Rescales a strided complex float vector without overflow");
    {
        int n = 2;
        float alpha = 1.0e-30F;
        float _Complex x[3] = {csetf(1.0e-30F, -2.0e-30F), csetf(7.0F, 9.0F), csetf(3.0e-30F, 4.0e-30F)};
        int incx = 2;

        csrscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0e-4F, "csrscl_ scales strided real part of x(1)");
        ASSERT_EQ_FLT(cimagf(x[0]), -2.0F, 1.0e-4F, "csrscl_ scales strided imag part of x(1)");
        ASSERT_EQ_FLT(crealf(x[2]), 3.0F, 1.0e-4F, "csrscl_ scales strided real part of x(2)");
        ASSERT_EQ_FLT(cimagf(x[2]), 4.0F, 1.0e-4F, "csrscl_ scales strided imag part of x(2)");
        ASSERT_EQ_FLT(crealf(x[1]), 7.0F, 0.0F, "csrscl_ leaves padding real part untouched");
        ASSERT_EQ_FLT(cimagf(x[1]), 9.0F, 0.0F, "csrscl_ leaves padding imag part untouched");
    }
}

int main(void) {
    srand(42);
    test_csrscl_basic();
    print_test_summary("csrscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
