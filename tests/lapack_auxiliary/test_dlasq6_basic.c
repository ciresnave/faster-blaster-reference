/* Focused tests for dlasq6_ */
#include "../test_common.h"

#include <stdlib.h>

extern int dlasq6_(int *i0, int *n0, double *z, int *pp);

static void test_dlasq6_basic(void) {
    TEST_SUITE("dlasq6_ basic");

    TEST_CASE("Returns zero for invalid bounds");
    {
        int i0 = 6;
        int n0 = 2;
        double z[1] = {1.0};
        int pp = 0;
        int result = dlasq6_(&i0, &n0, z, &pp);

        ASSERT_EQ_INT(result, 0, "dlasq6 invalid result");
    }

    TEST_CASE("Normalizes entries and stores the minimum at Z[0]");
    {
        int i0 = 1;
        int n0 = 4;
        double z[4] = {5.0, -2.0, -4.0, 1.0};
        int pp = 1;
        int result = dlasq6_(&i0, &n0, z, &pp);

        ASSERT_EQ_INT(result, 4, "dlasq6 result");
        ASSERT_EQ_DBL(z[0], 1.0, 0.0, "dlasq6 z0 minimum");
        ASSERT_EQ_DBL(z[2], 4.0, 0.0, "dlasq6 abs z2");
    }
}

int main(void) {
    srand(42);
    test_dlasq6_basic();
    print_test_summary("dlasq6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
