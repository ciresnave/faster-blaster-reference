/* Individual test for isamax_ (index of max abs value, single float) */
#include "../test_common.h"
#include <stdio.h>

extern int isamax_(int *n, const float *sx, int *incx);

static void test_isamax_basic(void) {
    TEST_SUITE("isamax_ basic");

    {
        TEST_CASE("isamax([1.5,-3.5,2.5,2.0]) = 2 (1-based, -3.5 largest abs)");
        int n = 4, incx = 1;
        float sx[4] = {1.5f, -3.5f, 2.5f, 2.0f};
        int result = isamax_(&n, sx, &incx);
        ASSERT_EQ_INT(result, 2, "isamax([1.5,-3.5,2.5,2.0]) == 2");
    }

    {
        TEST_CASE("isamax([1.0,-4.0,3.0]) = 2 (1-based, -4.0 largest abs)");
        int n = 3, incx = 1;
        float sx[3] = {1.0f, -4.0f, 3.0f};
        int result = isamax_(&n, sx, &incx);
        ASSERT_EQ_INT(result, 2, "isamax([1.0,-4.0,3.0]) == 2");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        float sx[1] = {NAN};
        int result = isamax_(&n, sx, &incx);

        ASSERT_EQ_INT(result, 0, "isamax zero length == 0");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 3;
        int incx = 0;
        float sx[3] = {1.0F, -4.0F, 3.0F};
        int result = isamax_(&n, sx, &incx);

        ASSERT_EQ_INT(result, 0, "isamax invalid stride == 0");
    }

    {
        TEST_CASE("honors non-unit stride and returns 1-based index");
        int n = 3;
        int incx = 2;
        float sx[5] = {1.0F, 99.0F, -5.0F, 77.0F, 4.0F};
        int result = isamax_(&n, sx, &incx);

        ASSERT_EQ_INT(result, 2, "isamax strided vector == 2");
    }

    {
        TEST_CASE("first maximum wins when magnitudes tie");
        int n = 4;
        int incx = 1;
        float sx[4] = {-6.0F, 2.0F, 6.0F, -1.0F};
        int result = isamax_(&n, sx, &incx);

        ASSERT_EQ_INT(result, 1, "isamax tie keeps first maximum");
    }

    {
        TEST_CASE("offset subset index uses only embedded window");
        int n = 3;
        int incx = 2;
        float sx[7] = {50.0F, 1.0F, 40.0F, -9.0F, 30.0F, 8.0F, 20.0F};
        int result = isamax_(&n, &sx[1], &incx);

        ASSERT_EQ_INT(result, 2, "isamax offset subset == 2");
    }
}

int main(void) {
    srand(42);
    test_isamax_basic();
    print_test_summary("isamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
