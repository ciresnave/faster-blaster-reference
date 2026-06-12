/* Tests for slaten_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaten_(int *n, float *d, float *e, int *iseed, float *work);

static void test_slaten_basic(void) {
    TEST_SUITE("slaten_ basic");

    TEST_CASE("Builds a constant tridiagonal pattern");
    {
        int n = 4;
        float d[4] = {9.0F, 8.0F, 7.0F, 6.0F};
        float e[4] = {5.0F, 4.0F, 3.0F, 2.0F};
        int iseed = 13;
        float work[3] = {1.0F, 2.0F, 3.0F};

        slaten_(&n, d, e, &iseed, work);

        ASSERT_EQ_FLT(d[0], 1.0F, 0.0F, "slaten d0");
        ASSERT_EQ_FLT(d[1], 1.0F, 0.0F, "slaten d1");
        ASSERT_EQ_FLT(d[2], 1.0F, 0.0F, "slaten d2");
        ASSERT_EQ_FLT(d[3], 1.0F, 0.0F, "slaten d3");
        ASSERT_EQ_FLT(e[0], 0.5F, 0.0F, "slaten e0");
        ASSERT_EQ_FLT(e[1], 0.5F, 0.0F, "slaten e1");
        ASSERT_EQ_FLT(e[2], 0.5F, 0.0F, "slaten e2");
        ASSERT_EQ_FLT(e[3], 2.0F, 0.0F, "slaten leaves e[n-1] untouched");
        ASSERT_EQ_INT(iseed, 13, "slaten leaves iseed unchanged");
        ASSERT_EQ_FLT(work[1], 2.0F, 0.0F, "slaten leaves work unchanged");
    }

    TEST_CASE("Leaves arrays unchanged for negative size");
    {
        int n = -1;
        float d[2] = {3.0F, 4.0F};
        float e[2] = {5.0F, 6.0F};
        int iseed = 17;
        float work[1] = {7.0F};

        slaten_(&n, d, e, &iseed, work);

        ASSERT_EQ_FLT(d[0], 3.0F, 0.0F, "slaten negative n keeps d0");
        ASSERT_EQ_FLT(e[1], 6.0F, 0.0F, "slaten negative n keeps e1");
        ASSERT_EQ_INT(iseed, 17, "slaten negative n keeps iseed");
    }
}

int main(void) {
    srand(42);
    test_slaten_basic();
    print_test_summary("slaten_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
