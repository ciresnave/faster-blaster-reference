/* Focused tests for slasq6_ */
#include "../test_common.h"

#include <stdlib.h>

extern int slasq6_(int *i0, int *n0, float *z, int *pp);

static void test_slasq6_basic(void) {
    TEST_SUITE("slasq6_ basic");

    TEST_CASE("Returns zero for invalid bounds");
    {
        int i0 = 5;
        int n0 = 2;
        float z[1] = {1.0F};
        int pp = 0;
        int result = slasq6_(&i0, &n0, z, &pp);

        ASSERT_EQ_INT(result, 0, "slasq6 invalid result");
    }

    TEST_CASE("Normalizes entries and stores the minimum at Z[0]");
    {
        int i0 = 1;
        int n0 = 4;
        float z[4] = {4.0F, -1.0F, -3.0F, 2.0F};
        int pp = 1;
        int result = slasq6_(&i0, &n0, z, &pp);

        ASSERT_EQ_INT(result, 4, "slasq6 result");
        ASSERT_EQ_FLT(z[0], 1.0F, 0.0F, "slasq6 z0 minimum");
        ASSERT_EQ_FLT(z[2], 3.0F, 0.0F, "slasq6 abs z2");
    }
}

int main(void) {
    srand(42);
    test_slasq6_basic();
    print_test_summary("slasq6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
