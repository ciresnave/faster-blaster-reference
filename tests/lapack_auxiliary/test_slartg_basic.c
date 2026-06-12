#include "../test_common.h"

extern void slartg_(const float *f, const float *g, float *cs, float *sn, float *r);

static void test_slartg_basic(void) {
    TEST_SUITE("slartg_ basic");
    TEST_CASE("3-4-5 real Givens rotation");
    {
        float f = 3.0F;
        float g = 4.0F;
        float cs = 0.0F;
        float sn = 0.0F;
        float r = 0.0F;

        slartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_FLT(cs, 0.6F, 1.0E-6F, "slartg cosine");
        ASSERT_EQ_FLT(sn, 0.8F, 1.0E-6F, "slartg sine");
        ASSERT_EQ_FLT(r, 5.0F, 1.0E-6F, "slartg radius");
        ASSERT_EQ_FLT((cs * cs) + (sn * sn), 1.0F, 1.0E-6F, "slartg unit rotation");
        ASSERT_EQ_FLT((-sn * f) + (cs * g), 0.0F, 1.0E-5F, "slartg annihilates second component");
    }

    TEST_CASE("Handles zero f with negative g using LAPACK sign convention");
    {
        float f = 0.0F;
        float g = -2.0F;
        float cs = -1.0F;
        float sn = 0.0F;
        float r = 0.0F;

        slartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_FLT(cs, 0.0F, 1.0E-6F, "slartg zero-f cosine");
        ASSERT_EQ_FLT(sn, -1.0F, 1.0E-6F, "slartg zero-f sine sign");
        ASSERT_EQ_FLT(r, 2.0F, 1.0E-6F, "slartg zero-f radius magnitude");
    }

    TEST_CASE("Scales large inputs without losing sign or orthogonality");
    {
        float f = -3.0e20F;
        float g = 4.0e20F;
        float cs = 0.0F;
        float sn = 0.0F;
        float r = 0.0F;

        slartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_FLT(cs, 0.6F, 1.0E-5F, "slartg scaled cosine");
        ASSERT_EQ_FLT(sn, -0.8F, 1.0E-5F, "slartg scaled sine");
        ASSERT_EQ_FLT(r, -5.0e20F, 1.0e15F, "slartg scaled radius");
        ASSERT_EQ_FLT((cs * cs) + (sn * sn), 1.0F, 1.0E-5F, "slartg scaled unit rotation");
        ASSERT_EQ_FLT((-sn * f) + (cs * g), 0.0F, 1.0e15F, "slartg scaled annihilation");
    }
}

int main(void) {
    srand(42);
    test_slartg_basic();
    print_test_summary("slartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
