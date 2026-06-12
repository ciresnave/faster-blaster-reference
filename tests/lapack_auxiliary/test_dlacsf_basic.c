/* Test for dlacsf_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlacsf_(int *n, double *d, double *s, int *info);

static void test_dlacsf_basic(void) {
    TEST_SUITE("dlacsf_ basic");

    TEST_CASE("computes inverse square-root scaling factors from diagonal magnitudes");
    {
        int n = 3;
        double d[3] = {4.0, 0.0, 9.0};
        double s[3] = {0.0, 0.0, 0.0};
        int info = -1;

        dlacsf_(&n, d, s, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(s[0], 0.5, 1.0e-12, "scale 0");
        ASSERT_EQ_DBL(s[1], 1.0, 0.0, "scale 1");
        ASSERT_EQ_DBL(s[2], 1.0 / 3.0, 1.0e-12, "scale 2");
    }

    TEST_CASE("negative n reports an error");
    {
        int n = -1;
        double d[1] = {4.0};
        double s[1] = {7.0};
        int info = 0;

        dlacsf_(&n, d, s, &info);
        ASSERT_EQ_INT(info, -1, "negative n info");
        ASSERT_EQ_DBL(s[0], 7.0, 0.0, "negative n preserves output");
    }
}

int main(void) {
    srand(42);
    test_dlacsf_basic();
    print_test_summary("dlacsf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
