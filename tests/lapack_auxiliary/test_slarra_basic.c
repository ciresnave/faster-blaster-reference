/* Test for slarra_ */
#include "../test_common.h"

extern void slarra_(const int *n, const float *d, float *e, float *e2, int *spltpnt, const float *rtol1,
                    const float *rtol2);

static void test_slarra_basic(void) {
    TEST_SUITE("slarra_ basic");
    TEST_CASE("Quick return for n <= 1");
    {
        int n = 1;
        float d[1] = {4.0F};
        float e[1] = {7.0F};
        float e2[1] = {49.0F};
        int spltpnt = 0;
        float rtol1 = 0.1F;
        float rtol2 = 0.1F;

        slarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(1, spltpnt, "slarra singleton split point");
        ASSERT_EQ_FLT(7.0F, e[0], 0.0F, "slarra singleton keeps e");
        ASSERT_EQ_FLT(49.0F, e2[0], 0.0F, "slarra singleton keeps e2");
    }
    TEST_CASE("Splits at first small off-diagonal");
    {
        int n = 4;
        float d[4] = {4.0F, 5.0F, 6.0F, 7.0F};
        float e[4] = {0.20F, 0.80F, 0.90F, 0.0F};
        float e2[4] = {0.04F, 0.64F, 0.81F, 0.0F};
        int spltpnt = 0;
        float rtol1 = 0.02F;
        float rtol2 = 0.03F;

        slarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(1, spltpnt, "slarra split point");
        ASSERT_EQ_FLT(0.0F, e[0], 0.0F, "slarra zeroed e at split");
        ASSERT_EQ_FLT(0.0F, e2[0], 0.0F, "slarra zeroed e2 at split");
        ASSERT_EQ_FLT(0.80F, e[1], 0.0F, "slarra keeps later e");
    }
    TEST_CASE("Leaves matrix unsplit when couplings stay large");
    {
        int n = 4;
        float d[4] = {4.0F, 5.0F, 6.0F, 7.0F};
        float e[4] = {0.50F, 0.80F, 0.90F, 0.0F};
        float e2[4] = {0.25F, 0.64F, 0.81F, 0.0F};
        int spltpnt = 0;
        float rtol1 = 0.01F;
        float rtol2 = 0.01F;

        slarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(4, spltpnt, "slarra no split point");
        ASSERT_EQ_FLT(0.50F, e[0], 0.0F, "slarra keeps e when no split");
    }
}

int main(void) {
    srand(42);
    test_slarra_basic();
    print_test_summary("slarra_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
