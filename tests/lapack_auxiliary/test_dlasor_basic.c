/* Tests for dlasor_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlasor_(char *id, int *n, double *d, int *info);

static void test_dlasor_basic(void) {
    TEST_SUITE("dlasor_ basic");

    TEST_CASE("Sorts values in increasing order for id='I'");
    {
        char id = 'I';
        int n = 4;
        double d[4] = {3.0, 1.0, 2.0, -4.0};
        int info = -1;

        dlasor_(&id, &n, d, &info);

        ASSERT_EQ_INT(info, 0, "dlasor increasing info");
        ASSERT_EQ_DBL(d[0], -4.0, 0.0, "dlasor increasing d0");
        ASSERT_EQ_DBL(d[1], 1.0, 0.0, "dlasor increasing d1");
        ASSERT_EQ_DBL(d[2], 2.0, 0.0, "dlasor increasing d2");
        ASSERT_EQ_DBL(d[3], 3.0, 0.0, "dlasor increasing d3");
    }

    TEST_CASE("Sorts values in decreasing order for non-increasing ids");
    {
        char id = 'D';
        int n = 4;
        double d[4] = {3.0, 1.0, 2.0, -4.0};
        int info = -1;

        dlasor_(&id, &n, d, &info);

        ASSERT_EQ_INT(info, 0, "dlasor decreasing info");
        ASSERT_EQ_DBL(d[0], 3.0, 0.0, "dlasor decreasing d0");
        ASSERT_EQ_DBL(d[1], 2.0, 0.0, "dlasor decreasing d1");
        ASSERT_EQ_DBL(d[2], 1.0, 0.0, "dlasor decreasing d2");
        ASSERT_EQ_DBL(d[3], -4.0, 0.0, "dlasor decreasing d3");
    }

    TEST_CASE("Leaves trivial input unchanged");
    {
        char id = 'I';
        int n = 1;
        double d[1] = {5.5};
        int info = -1;

        dlasor_(&id, &n, d, &info);

        ASSERT_EQ_INT(info, 0, "dlasor trivial info");
        ASSERT_EQ_DBL(d[0], 5.5, 0.0, "dlasor trivial leaves element unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlasor_basic();
    print_test_summary("dlasor_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
