/* Individual test for sasum_ (single float absolute sum) */
#include "../test_common.h"
#include <stdio.h>

extern float sasum_(int *n, const float *sx, int *incx);

static void test_sasum_basic(void) {
    TEST_SUITE("sasum_ basic");

    {
        TEST_CASE("sasum([-1,2,-3,4]) = 10.0f");
        int n = 4, incx = 1;
        float sx[4] = {-1.0f, 2.0f, -3.0f, 4.0f};
        float result = sasum_(&n, sx, &incx);
        ASSERT_EQ_FLT(result, 10.0f, 1e-5f, "sasum([-1,2,-3,4]) == 10");
    }

    {
        TEST_CASE("sasum([-1.5f,2.5f,-1.0f]) = 5.0f");
        int n = 3, incx = 1;
        float sx[3] = {-1.5f, 2.5f, -1.0f};
        float result = sasum_(&n, sx, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-5f, "sasum([-1.5,2.5,-1.0]) == 5");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        float sx[1] = {NAN};
        float result = sasum_(&n, sx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "sasum zero length == 0");
    }

    {
        TEST_CASE("honors non-unit stride");
        int n = 2;
        int incx = 2;
        float sx[3] = {-1.0f, 99.0f, 3.5f};
        float result = sasum_(&n, sx, &incx);

        ASSERT_EQ_FLT(result, 4.5f, 1e-6f, "sasum non-unit stride == 4.5");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 2;
        int incx = 0;
        float sx[2] = {-1.0f, 3.5f};
        float result = sasum_(&n, sx, &incx);

        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "sasum invalid stride == 0");
    }

    {
        TEST_CASE("offset subset absolute sum uses only embedded window");
        int n = 2;
        int incx = 2;
        float sx[5] = {99.0f, -1.0f, 77.0f, 3.5f, 55.0f};
        float result = sasum_(&n, &sx[1], &incx);

        ASSERT_EQ_FLT(result, 4.5f, 1e-6f, "sasum offset subset == 4.5");
    }
}

int main(void) {
    srand(42);
    test_sasum_basic();
    print_test_summary("sasum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
