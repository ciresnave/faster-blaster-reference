/* Test for stiequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void stiequ_(int *n, float *d, float *e, float *s, float *scond, float *amax, int *info);

static void test_stiequ_basic(void) {
    TEST_SUITE("stiequ_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        int info = 0;
        float d[1] = {2.0F};
        float e[1] = {3.0F};
        float s[1] = {9.0F};
        float scond = 7.0F;
        float amax = 5.0F;

        stiequ_(&n, d, e, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "stiequ_ reports invalid n");
        ASSERT_EQ_FLT(s[0], 9.0F, 0.0F, "stiequ_ leaves scaling untouched after n error");
        ASSERT_EQ_FLT(scond, 7.0F, 0.0F, "stiequ_ leaves scond untouched after n error");
        ASSERT_EQ_FLT(amax, 5.0F, 0.0F, "stiequ_ leaves amax untouched after n error");
    }

    TEST_CASE("quick-return with n=0 leaves outputs untouched");
    {
        int n = 0;
        int info = -1;
        float d[1] = {2.0F};
        float e[1] = {3.0F};
        float s[1] = {9.0F};
        float scond = 7.0F;
        float amax = 5.0F;

        stiequ_(&n, d, e, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "stiequ_ quick return succeeds");
        ASSERT_EQ_FLT(s[0], 9.0F, 0.0F, "stiequ_ quick return preserves scaling");
        ASSERT_EQ_FLT(scond, 7.0F, 0.0F, "stiequ_ quick return preserves scond");
        ASSERT_EQ_FLT(amax, 5.0F, 0.0F, "stiequ_ quick return preserves amax");
    }

    TEST_CASE("sets unit scaling and reports the maximum absolute tridiagonal entry");
    {
        int n = 3;
        int info = -1;
        float d[3] = {-2.0F, 4.5F, -1.5F};
        float e[2] = {3.0F, -6.0F};
        float s[3] = {0.0F, 0.0F, 0.0F};
        float scond = 0.0F;
        float amax = 0.0F;
        const float expected_s[3] = {1.0F, 1.0F, 1.0F};

        stiequ_(&n, d, e, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "stiequ_ data case succeeds");
        ASSERT_TRUE(compare_float_array(s, expected_s, 3, 0.0F), "stiequ_ sets all scaling entries to one");
        ASSERT_EQ_FLT(scond, 1.0F, 0.0F, "stiequ_ sets scond to one");
        ASSERT_EQ_FLT(amax, 6.0F, 0.0F, "stiequ_ reports max absolute entry across d and e");
    }
}

int main(void) {
    srand(42);
    test_stiequ_basic();
    print_test_summary("stiequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
