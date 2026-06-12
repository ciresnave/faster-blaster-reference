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

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        double dx[1] = {NAN};
        int result = idamax_(&n, dx, &incx);

        ASSERT_EQ_INT(result, 0, "idamax zero length == 0");
    }

    {
        TEST_CASE("invalid nonpositive stride returns zero");
        int n = 3;
        int incx = 0;
        double dx[3] = {1.0, -4.0, 3.0};
        int result = idamax_(&n, dx, &incx);

        ASSERT_EQ_INT(result, 0, "idamax invalid stride == 0");
    }

    {
        TEST_CASE("honors non-unit stride and returns 1-based index");
        int n = 3;
        int incx = 2;
        double dx[5] = {1.0, 99.0, -5.0, 77.0, 4.0};
        int result = idamax_(&n, dx, &incx);

        ASSERT_EQ_INT(result, 2, "idamax strided vector == 2");
    }

    {
        TEST_CASE("first maximum wins when magnitudes tie");
        int n = 4;
        int incx = 1;
        double dx[4] = {-6.0, 2.0, 6.0, -1.0};
        int result = idamax_(&n, dx, &incx);

        ASSERT_EQ_INT(result, 1, "idamax tie keeps first maximum");
    }

    {
        TEST_CASE("offset subset index uses only embedded window");
        int n = 3;
        int incx = 2;
        double dx[7] = {50.0, 1.0, 40.0, -9.0, 30.0, 8.0, 20.0};
        int result = idamax_(&n, &dx[1], &incx);

        ASSERT_EQ_INT(result, 2, "idamax offset subset == 2");
    }
}

int main(void) {
    srand(42);
    test_idamax_basic();
    print_test_summary("idamax_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
