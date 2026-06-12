/* Test for slacsf_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slacsf_(int *n, float *d, float *s, int *info);

static void test_slacsf_basic(void) {
    TEST_SUITE("slacsf_ basic");

    TEST_CASE("computes inverse square-root scaling factors from diagonal magnitudes");
    {
        int n = 3;
        float d[3] = {4.0F, 0.0F, 9.0F};
        float s[3] = {0.0F, 0.0F, 0.0F};
        int info = -1;

        slacsf_(&n, d, s, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0e-6F, "scale 0");
        ASSERT_EQ_FLT(s[1], 1.0F, 0.0F, "scale 1");
        ASSERT_EQ_FLT(s[2], 1.0F / 3.0F, 1.0e-6F, "scale 2");
    }

    TEST_CASE("negative n reports an error");
    {
        int n = -1;
        float d[1] = {4.0F};
        float s[1] = {7.0F};
        int info = 0;

        slacsf_(&n, d, s, &info);
        ASSERT_EQ_INT(info, -1, "negative n info");
        ASSERT_EQ_FLT(s[0], 7.0F, 0.0F, "negative n preserves output");
    }
}

int main(void) {
    srand(42);
    test_slacsf_basic();
    print_test_summary("slacsf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
