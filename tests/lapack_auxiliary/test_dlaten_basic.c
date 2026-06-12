/* Tests for dlaten_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaten_(int *n, double *d, double *e, int *iseed, double *work);

static void test_dlaten_basic(void) {
    TEST_SUITE("dlaten_ basic");

    TEST_CASE("Builds a constant tridiagonal pattern");
    {
        int n = 4;
        double d[4] = {9.0, 8.0, 7.0, 6.0};
        double e[4] = {5.0, 4.0, 3.0, 2.0};
        int iseed = 13;
        double work[3] = {1.0, 2.0, 3.0};

        dlaten_(&n, d, e, &iseed, work);

        ASSERT_EQ_DBL(d[0], 1.0, 0.0, "dlaten d0");
        ASSERT_EQ_DBL(d[1], 1.0, 0.0, "dlaten d1");
        ASSERT_EQ_DBL(d[2], 1.0, 0.0, "dlaten d2");
        ASSERT_EQ_DBL(d[3], 1.0, 0.0, "dlaten d3");
        ASSERT_EQ_DBL(e[0], 0.5, 0.0, "dlaten e0");
        ASSERT_EQ_DBL(e[1], 0.5, 0.0, "dlaten e1");
        ASSERT_EQ_DBL(e[2], 0.5, 0.0, "dlaten e2");
        ASSERT_EQ_DBL(e[3], 2.0, 0.0, "dlaten leaves e[n-1] untouched");
        ASSERT_EQ_INT(iseed, 13, "dlaten leaves iseed unchanged");
        ASSERT_EQ_DBL(work[1], 2.0, 0.0, "dlaten leaves work unchanged");
    }

    TEST_CASE("Leaves arrays unchanged for negative size");
    {
        int n = -1;
        double d[2] = {3.0, 4.0};
        double e[2] = {5.0, 6.0};
        int iseed = 17;
        double work[1] = {7.0};

        dlaten_(&n, d, e, &iseed, work);

        ASSERT_EQ_DBL(d[0], 3.0, 0.0, "dlaten negative n keeps d0");
        ASSERT_EQ_DBL(e[1], 6.0, 0.0, "dlaten negative n keeps e1");
        ASSERT_EQ_INT(iseed, 17, "dlaten negative n keeps iseed");
    }
}

int main(void) {
    srand(42);
    test_dlaten_basic();
    print_test_summary("dlaten_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
