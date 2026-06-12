/* Test for dpertb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dpertb_(int *n, double *d, double *e, double *sep, double *bound);

static void test_dpertb_basic(void) {
    TEST_SUITE("dpertb_ basic");

    TEST_CASE("computes the current perturbation bound from tridiagonal row sums");
    {
        int n = 3;
        double d[3] = {2.0, -4.0, 1.0};
        double e[2] = {1.0, 2.0};
        double sep = 0.5;
        double bound = 0.0;

        dpertb_(&n, d, e, &sep, &bound);
        ASSERT_EQ_DBL(bound, 3.108624468950438e-15, 1.0e-27, "bound formula");
    }

    TEST_CASE("small separation clamps the denominator to epsilon");
    {
        int n = 3;
        double d[3] = {2.0, -4.0, 1.0};
        double e[2] = {1.0, 2.0};
        double sep = 0.0;
        double bound = 0.0;

        dpertb_(&n, d, e, &sep, &bound);
        ASSERT_EQ_DBL(bound, 7.0, 1.0e-12, "clamped denominator bound");
    }

    TEST_CASE("non-positive n leaves bound unchanged");
    {
        int n = 0;
        double d[1] = {1.0};
        double e[1] = {1.0};
        double sep = 1.0;
        double bound = 9.0;

        dpertb_(&n, d, e, &sep, &bound);
        ASSERT_EQ_DBL(bound, 9.0, 0.0, "quick return bound");
    }
}

int main(void) {
    srand(42);
    test_dpertb_basic();
    print_test_summary("dpertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
