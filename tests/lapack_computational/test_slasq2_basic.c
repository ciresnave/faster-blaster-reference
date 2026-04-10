/* Focused tests for slasq2_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasq2_(int *n, float *z, int *info);

static void test_slasq2_basic(void) {
    TEST_SUITE("slasq2_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        int info = 0;
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slasq2_(&n, z, &info);

        ASSERT_EQ_INT(info, -1, "slasq2 invalid n");
    }

    TEST_CASE("Makes the qd-array entries non-negative");
    {
        int n = 4;
        int info = -1;
        float z[4] = {-1.0F, 2.5F, -3.0F, 4.5F};

        slasq2_(&n, z, &info);

        ASSERT_EQ_INT(info, 0, "slasq2 info");
        ASSERT_EQ_FLT(z[0], 1.0F, 0.0F, "slasq2 abs z0");
        ASSERT_EQ_FLT(z[2], 3.0F, 0.0F, "slasq2 abs z2");
    }
}

int main(void) {
    srand(42);
    test_slasq2_basic();
    print_test_summary("slasq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
