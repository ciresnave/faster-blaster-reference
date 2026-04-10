/* Focused tests for dlasq2_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasq2_(int *n, double *z, int *info);

static void test_dlasq2_basic(void) {
    TEST_SUITE("dlasq2_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        int info = 0;
        double z[4] = {0.0, 0.0, 0.0, 0.0};

        dlasq2_(&n, z, &info);

        ASSERT_EQ_INT(info, -1, "dlasq2 invalid n");
    }

    TEST_CASE("Makes the qd-array entries non-negative");
    {
        int n = 4;
        int info = -1;
        double z[4] = {-1.0, 2.5, -3.0, 4.5};

        dlasq2_(&n, z, &info);

        ASSERT_EQ_INT(info, 0, "dlasq2 info");
        ASSERT_EQ_DBL(z[0], 1.0, 0.0, "dlasq2 abs z0");
        ASSERT_EQ_DBL(z[2], 3.0, 0.0, "dlasq2 abs z2");
    }
}

int main(void) {
    srand(42);
    test_dlasq2_basic();
    print_test_summary("dlasq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
