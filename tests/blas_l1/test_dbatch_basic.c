/* Individual test for dbatch_ */
#include "../test_common.h"
#include <stdio.h>

extern void dbatch_(const int *n, const double *alpha, const double *x, const int *incx, double *y, const int *incy,
                    const int *batch_count);

static void test_dbatch_basic(void) {
    TEST_CASE("dbatch: batch_count=2, n=2, alpha=1.0");
    {
        int n = 2, incx = 1, incy = 1, batch_count = 2;
        double alpha = 1.0;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double y[4] = {5.0, 6.0, 7.0, 8.0};
        double expected[4] = {6.0, 8.0, 10.0, 12.0};
        dbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1e-10), "dbatch batch_count=2 result mismatch");
    }

    TEST_CASE("dbatch: batch_count=1, n=3, alpha=2.0");
    {
        int n = 3, incx = 1, incy = 1, batch_count = 1;
        double alpha = 2.0;
        double x[3] = {1.0, 2.0, 3.0};
        double y[3] = {0.0, 0.0, 0.0};
        double expected[3] = {2.0, 4.0, 6.0};
        dbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_double_array(y, expected, 3, 1e-10), "dbatch batch_count=1 result mismatch");
    }

    TEST_CASE("dbatch: batch_count=2, n=2, alpha=0.0");
    {
        int n = 2, incx = 1, incy = 1, batch_count = 2;
        double alpha = 0.0;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double y[4] = {5.0, 6.0, 7.0, 8.0};
        double expected[4] = {5.0, 6.0, 7.0, 8.0};
        dbatch_(&n, &alpha, x, &incx, y, &incy, &batch_count);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1e-10), "dbatch alpha=0 should not change y");
    }
}

int main(void) {
    test_dbatch_basic();
    print_test_summary("dbatch_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
