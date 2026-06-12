/* Tests for dlakx_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlakx_(int *n, double *d, double *e, int *k, double *c, double *s, double *xmin, double *xmax);

static void test_dlakx_basic(void) {
    TEST_SUITE("dlakx_ basic");

    TEST_CASE("n less than one zeros both bounds");
    {
        int n = 0;
        int k = 1;
        double d[1] = {1.0};
        double e[1] = {2.0};
        double c = -3.0;
        double s = 4.0;
        double xmin = 7.0;
        double xmax = 8.0;

        dlakx_(&n, d, e, &k, &c, &s, &xmin, &xmax);

        ASSERT_EQ_DBL(xmin, 0.0, 0.0, "dlakx n<1 xmin");
        ASSERT_EQ_DBL(xmax, 0.0, 0.0, "dlakx n<1 xmax");
    }

    TEST_CASE("bounds expand by absolute center plus absolute shift");
    {
        int n = 3;
        int k = 2;
        double d[3] = {1.0, 2.0, 3.0};
        double e[2] = {4.0, 5.0};
        double c = 2.0;
        double s = -1.5;
        double xmin = 0.0;
        double xmax = 0.0;

        dlakx_(&n, d, e, &k, &c, &s, &xmin, &xmax);

        ASSERT_EQ_DBL(xmin, -1.5, 0.0, "dlakx shifted xmin");
        ASSERT_EQ_DBL(xmax, 5.5, 0.0, "dlakx shifted xmax");
    }

    TEST_CASE("negative center still uses absolute radius components");
    {
        int n = 2;
        int k = 1;
        double d[2] = {1.0, 2.0};
        double e[1] = {3.0};
        double c = -3.0;
        double s = 1.0;
        double xmin = 0.0;
        double xmax = 0.0;

        dlakx_(&n, d, e, &k, &c, &s, &xmin, &xmax);

        ASSERT_EQ_DBL(xmin, -7.0, 0.0, "dlakx negative center xmin");
        ASSERT_EQ_DBL(xmax, 1.0, 0.0, "dlakx negative center xmax");
    }
}

int main(void) {
    srand(42);
    test_dlakx_basic();
    print_test_summary("dlakx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
