/* Individual test for idamax_ (index of max abs value, double float) */
#include "../test_common.h"
#include <stdio.h>

extern int idamax_(int *n, const double *dx, int *incx);

static void test_idamax_basic(void) {
    TEST_SUITE("idamax_ basic");

    {
        TEST_CASE("idamax([1.0,-4.0,3.0,2.0]) = 2 (1-based)");
        int n = 4, incx = 1;
        double dx[4] = {1.0, -4.0, 3.0, 2.0};
        int result = idamax_(&n, dx, &incx);
        ASSERT_EQ_INT(result, 2, "idamax([1.0,-4.0,3.0,2.0]) == 2");
    }

    {
        TEST_CASE("idamax([1.0,0.0,0.0,0.0,-2.0]) = 5 (1-based)");
        int n = 5, incx = 1;
        double dx[5] = {1.0, 0.0, 0.0, 0.0, -2.0};
        int result = idamax_(&n, dx, &incx);
        ASSERT_EQ_INT(result, 5, "idamax([1,0,0,0,-2]) == 5");
    }
}

int main(void) {
    srand(42);
    test_idamax_basic();
    print_test_summary("idamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
