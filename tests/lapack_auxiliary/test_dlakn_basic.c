/* Tests for dlakn_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlakn_(int *n, double *d, double *e, double *e2, double *kn);

static void test_dlakn_basic(void) {
    TEST_SUITE("dlakn_ basic");

    TEST_CASE("n less than one returns zero");
    {
        int n = 0;
        double d[1] = {7.0};
        double e[1] = {5.0};
        double e2[1] = {3.0};
        double kn = -1.0;

        dlakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_DBL(kn, 0.0, 0.0, "dlakn n<1 kn");
    }

    TEST_CASE("returns the maximum absolute value across d and e");
    {
        int n = 4;
        double d[4] = {-1.5, 2.25, -0.5, 1.0};
        double e[3] = {-3.5, 0.25, -2.0};
        double e2[3] = {9.0, 16.0, 25.0};
        double kn = 0.0;

        dlakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_DBL(kn, 3.5, 0.0, "dlakn max abs over d and e");
    }

    TEST_CASE("all-zero inputs fall back to one");
    {
        int n = 3;
        double d[3] = {0.0, 0.0, 0.0};
        double e[2] = {0.0, 0.0};
        double e2[2] = {4.0, 9.0};
        double kn = 0.0;

        dlakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_DBL(kn, 1.0, 0.0, "dlakn zero fallback");
    }

    TEST_CASE("n equals one ignores off-diagonal storage");
    {
        int n = 1;
        double d[1] = {-2.0};
        double e[1] = {99.0};
        double e2[1] = {123.0};
        double kn = 0.0;

        dlakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_DBL(kn, 2.0, 0.0, "dlakn n=1 ignores e");
    }
}

int main(void) {
    srand(42);
    test_dlakn_basic();
    print_test_summary("dlakn_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
