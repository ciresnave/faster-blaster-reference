/* Focused tests for slasq1_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasq1_(int *n, float *d, float *e, float *work, int *info);

static void test_slasq1_basic(void) {
    TEST_SUITE("slasq1_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        int info = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slasq1_(&n, d, e, work, &info);

        ASSERT_EQ_INT(info, -1, "slasq1 invalid n");
    }

    TEST_CASE("Copies absolute diagonal values into WORK");
    {
        int n = 3;
        int info = -1;
        float d[3] = {-1.5F, 2.0F, -3.5F};
        float e[3] = {-0.5F, 1.0F, -1.5F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slasq1_(&n, d, e, work, &info);

        ASSERT_EQ_INT(info, 0, "slasq1 info");
        ASSERT_EQ_FLT(d[0], 1.5F, 0.0F, "slasq1 abs d0");
        ASSERT_EQ_FLT(e[2], 1.5F, 0.0F, "slasq1 abs e2");
        ASSERT_EQ_FLT(work[2], 3.5F, 0.0F, "slasq1 work[2]");
    }
}

int main(void) {
    srand(42);
    test_slasq1_basic();
    print_test_summary("slasq1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
