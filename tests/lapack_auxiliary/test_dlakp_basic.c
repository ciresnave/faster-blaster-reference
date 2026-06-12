/* Tests for dlakp_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlakp_(int *n, double *d, double *e, int *k, double *z, double *w, double *lambd, double *relerr);

static void test_dlakp_basic(void) {
    TEST_SUITE("dlakp_ basic");

    TEST_CASE("n less than one returns zero relative error");
    {
        int n = 0;
        int k = 2;
        double d[2] = {1.0, 2.0};
        double e[1] = {3.0};
        double z[2] = {4.0, 5.0};
        double w = -6.0;
        double lambd = 2.0;
        double relerr = -1.0;

        dlakp_(&n, d, e, &k, z, &w, &lambd, &relerr);

        ASSERT_EQ_DBL(relerr, 0.0, 0.0, "dlakp n<1 relerr");
    }

    TEST_CASE("nonzero denominator returns absolute ratio");
    {
        int n = 3;
        int k = 1;
        double d[3] = {1.0, 2.0, 3.0};
        double e[2] = {4.0, 5.0};
        double z[3] = {6.0, 7.0, 8.0};
        double w = -3.0;
        double lambd = -12.0;
        double relerr = 0.0;

        dlakp_(&n, d, e, &k, z, &w, &lambd, &relerr);

        ASSERT_EQ_DBL(relerr, 0.25, 0.0, "dlakp abs ratio");
    }

    TEST_CASE("zero denominator falls back to absolute numerator");
    {
        int n = 2;
        int k = 1;
        double d[2] = {1.0, 2.0};
        double e[1] = {3.0};
        double z[2] = {4.0, 5.0};
        double w = -3.5;
        double lambd = 0.0;
        double relerr = 0.0;

        dlakp_(&n, d, e, &k, z, &w, &lambd, &relerr);

        ASSERT_EQ_DBL(relerr, 3.5, 0.0, "dlakp zero denominator fallback");
    }
}

int main(void) {
    srand(42);
    test_dlakp_basic();
    print_test_summary("dlakp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
