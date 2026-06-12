/* Tests for slasor_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slasor_(char *id, int *n, float *d, int *info);

static void test_slasor_basic(void) {
    TEST_SUITE("slasor_ basic");

    TEST_CASE("Sorts values in increasing order for id='I'");
    {
        char id = 'I';
        int n = 4;
        float d[4] = {3.0F, 1.0F, 2.0F, -4.0F};
        int info = -1;

        slasor_(&id, &n, d, &info);

        ASSERT_EQ_INT(info, 0, "slasor increasing info");
        ASSERT_EQ_FLT(d[0], -4.0F, 0.0F, "slasor increasing d0");
        ASSERT_EQ_FLT(d[1], 1.0F, 0.0F, "slasor increasing d1");
        ASSERT_EQ_FLT(d[2], 2.0F, 0.0F, "slasor increasing d2");
        ASSERT_EQ_FLT(d[3], 3.0F, 0.0F, "slasor increasing d3");
    }

    TEST_CASE("Sorts values in decreasing order for non-increasing ids");
    {
        char id = 'D';
        int n = 4;
        float d[4] = {3.0F, 1.0F, 2.0F, -4.0F};
        int info = -1;

        slasor_(&id, &n, d, &info);

        ASSERT_EQ_INT(info, 0, "slasor decreasing info");
        ASSERT_EQ_FLT(d[0], 3.0F, 0.0F, "slasor decreasing d0");
        ASSERT_EQ_FLT(d[1], 2.0F, 0.0F, "slasor decreasing d1");
        ASSERT_EQ_FLT(d[2], 1.0F, 0.0F, "slasor decreasing d2");
        ASSERT_EQ_FLT(d[3], -4.0F, 0.0F, "slasor decreasing d3");
    }

    TEST_CASE("Leaves trivial input unchanged");
    {
        char id = 'I';
        int n = 1;
        float d[1] = {5.5F};
        int info = -1;

        slasor_(&id, &n, d, &info);

        ASSERT_EQ_INT(info, 0, "slasor trivial info");
        ASSERT_EQ_FLT(d[0], 5.5F, 0.0F, "slasor trivial leaves element unchanged");
    }
}

int main(void) {
    srand(42);
    test_slasor_basic();
    print_test_summary("slasor_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
