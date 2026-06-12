/* Test for cberb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cberb_(int *n, int *nrhs, float *x, int *ldx, float *berr);

static void test_cberb_basic(void) {
    TEST_SUITE("cberb_ basic");

    TEST_CASE("computes maximum epsilon-scaled magnitude for each right-hand side");
    {
        int n = 2;
        int nrhs = 2;
        int ldx = 2;
        float x[8] = {1.0F, 2.0F, 3.0F, 4.0F, 0.5F, 0.5F, 1.0F, 0.0F};
        float berr[2] = {0.0F, 0.0F};

        cberb_(&n, &nrhs, x, &ldx, berr);
        ASSERT_EQ_FLT(berr[0], 8.3446503e-7F, 1.0e-11F, "rhs 0 berr");
        ASSERT_EQ_FLT(berr[1], 1.1920929e-7F, 1.0e-11F, "rhs 1 berr");
    }

    TEST_CASE("non-positive dimensions leave outputs unchanged");
    {
        int n = 0;
        int nrhs = 1;
        int ldx = 1;
        float x[2] = {1.0F, 0.0F};
        float berr[1] = {9.0F};

        cberb_(&n, &nrhs, x, &ldx, berr);
        ASSERT_EQ_FLT(berr[0], 9.0F, 0.0F, "quick return berr");
    }
}

int main(void) {
    srand(42);
    test_cberb_basic();
    print_test_summary("cberb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
