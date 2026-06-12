/* Individual test for snrm2_ (single float Euclidean norm) */
#include "../test_common.h"
#include <stdio.h>

extern float snrm2_(int *n, const float *sx, int *incx);

static void test_snrm2_basic(void) {
    TEST_SUITE("snrm2_ basic");

    {
        TEST_CASE("norm([3,4]) = 5.0f");
        int n = 2, incx = 1;
        float sx[2] = {3.0f, 4.0f};
        float result = snrm2_(&n, sx, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "snrm2([3,4]) == 5");
    }

    {
        TEST_CASE("norm([1,1,1,1]) = 2.0f");
        int n = 4, incx = 1;
        float sx[4] = {1.0f, 1.0f, 1.0f, 1.0f};
        float result = snrm2_(&n, sx, &incx);
        ASSERT_EQ_FLT(result, 2.0f, 1e-5f, "snrm2([1,1,1,1]) == 2");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        float sx[1] = {NAN};
        float result = snrm2_(&n, sx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "snrm2 zero length == 0");
    }

    {
        TEST_CASE("honors non-unit stride");
        int n = 2;
        int incx = 2;
        float sx[3] = {3.0f, 99.0f, 4.0f};
        float result = snrm2_(&n, sx, &incx);

        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "snrm2 non-unit stride == 5");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        float sx[2] = {3.0f, 4.0f};
        float result = snrm2_(&n, sx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "snrm2 invalid stride == 0");
    }

    {
        TEST_CASE("offset subset norm uses only embedded window");
        int n = 2;
        int incx = 2;
        float sx[5] = {99.0f, 2.0f, 77.0f, 3.0f, 55.0f};
        float result = snrm2_(&n, &sx[1], &incx);

        ASSERT_EQ_FLT(result, 3.6055513f, 1e-5f, "snrm2 offset subset == sqrt(13)");
    }
}

int main(void) {
    srand(42);
    test_snrm2_basic();
    print_test_summary("snrm2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
