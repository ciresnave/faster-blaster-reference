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
}

int main(void) {
    srand(42);
    test_isamax_basic();
    print_test_summary("isamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
