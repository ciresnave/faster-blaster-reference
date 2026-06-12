/* Tests for dlaks_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaks_(int *n, double *d, double *e, int *k, double *c, double *s);

static void test_dlaks_basic(void) {
    TEST_SUITE("dlaks_ basic");

    TEST_CASE("invalid arguments return zero disc");
    {
        int n = 0;
        int k = 0;
        double d[1] = {7.0};
        double e[1] = {3.0};
        double c = -1.0;
        double s = -1.0;

        dlaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_DBL(c, 0.0, 0.0, "dlaks invalid center");
        ASSERT_EQ_DBL(s, 0.0, 0.0, "dlaks invalid radius");
    }

    TEST_CASE("first row uses the first off-diagonal only");
    {
        int n = 4;
        int k = 1;
        double d[4] = {4.0, -2.0, 7.0, 1.5};
        double e[3] = {-1.25, 3.5, -2.0};
        double c = 0.0;
        double s = 0.0;

        dlaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_DBL(c, 4.0, 0.0, "dlaks first center");
        ASSERT_EQ_DBL(s, 1.25, 0.0, "dlaks first radius");
    }

    TEST_CASE("interior row sums both adjacent off-diagonals");
    {
        int n = 4;
        int k = 2;
        double d[4] = {4.0, -2.0, 7.0, 1.5};
        double e[3] = {-1.25, 3.5, -2.0};
        double c = 0.0;
        double s = 0.0;

        dlaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_DBL(c, -2.0, 0.0, "dlaks interior center");
        ASSERT_EQ_DBL(s, 4.75, 0.0, "dlaks interior radius");
    }

    TEST_CASE("last row uses the trailing off-diagonal only");
    {
        int n = 4;
        int k = 4;
        double d[4] = {4.0, -2.0, 7.0, 1.5};
        double e[3] = {-1.25, 3.5, -2.0};
        double c = 0.0;
        double s = 0.0;

        dlaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_DBL(c, 1.5, 0.0, "dlaks last center");
        ASSERT_EQ_DBL(s, 2.0, 0.0, "dlaks last radius");
    }

    TEST_CASE("single element matrix has zero radius");
    {
        int n = 1;
        int k = 1;
        double d[1] = {-6.0};
        double e[1] = {123.0};
        double c = 0.0;
        double s = 0.0;

        dlaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_DBL(c, -6.0, 0.0, "dlaks single center");
        ASSERT_EQ_DBL(s, 0.0, 0.0, "dlaks single radius");
    }
}

int main(void) {
    srand(42);
    test_dlaks_basic();
    print_test_summary("dlaks_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
