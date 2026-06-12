/* Test for slasv3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasv3_(float *f, float *g, float *h, float *sv1, float *sv2, float *ssmin, float *ssmax, float *snr, float *thr, int *info);

static void test_slasv3_basic(void) {
    TEST_SUITE("slasv3_ basic");

    TEST_CASE("zero matrix returns zero singular values and identity rotation");
    {
        float f = 0.0F;
        float g = 0.0F;
        float h = 0.0F;
        float sv1 = -1.0F;
        float sv2 = -1.0F;
        float ssmin = -1.0F;
        float ssmax = -1.0F;
        float snr = -1.0F;
        float thr = -1.0F;
        int info = -1;

        slasv3_(&f, &g, &h, &sv1, &sv2, &ssmin, &ssmax, &snr, &thr, &info);

        ASSERT_EQ_INT(0, info, "slasv3_ zero matrix info");
        ASSERT_EQ_FLT(sv1, 0.0F, 0.0F, "slasv3_ zero matrix sv1");
        ASSERT_EQ_FLT(sv2, 0.0F, 0.0F, "slasv3_ zero matrix sv2");
        ASSERT_EQ_FLT(ssmin, 0.0F, 0.0F, "slasv3_ zero matrix ssmin");
        ASSERT_EQ_FLT(ssmax, 0.0F, 0.0F, "slasv3_ zero matrix ssmax");
        ASSERT_EQ_FLT(snr, 1.0F, 0.0F, "slasv3_ zero matrix snr");
        ASSERT_EQ_FLT(thr, 0.0F, 0.0F, "slasv3_ zero matrix thr");
    }

    TEST_CASE("diagonal case returns the two absolute diagonal values");
    {
        float f = 3.0F;
        float g = 4.0F;
        float h = 0.0F;
        float sv1 = -1.0F;
        float sv2 = -1.0F;
        float ssmin = -1.0F;
        float ssmax = -1.0F;
        float snr = -1.0F;
        float thr = -1.0F;
        int info = -1;

        slasv3_(&f, &g, &h, &sv1, &sv2, &ssmin, &ssmax, &snr, &thr, &info);

        ASSERT_EQ_INT(0, info, "slasv3_ diagonal case info");
        ASSERT_EQ_FLT(ssmax, 4.0F, 1.0E-6F, "slasv3_ diagonal case ssmax");
        ASSERT_EQ_FLT(ssmin, 3.0F, 1.0E-6F, "slasv3_ diagonal case ssmin");
        ASSERT_EQ_FLT(sv1, 4.0F, 1.0E-6F, "slasv3_ diagonal case sv1");
        ASSERT_EQ_FLT(sv2, 3.0F, 1.0E-6F, "slasv3_ diagonal case sv2");
        ASSERT_EQ_FLT(snr, 1.0F, 0.0F, "slasv3_ diagonal case snr");
        ASSERT_EQ_FLT(thr, 0.0F, 0.0F, "slasv3_ diagonal case thr");
    }

    TEST_CASE("off-diagonal case computes a nontrivial rotation and singular values");
    {
        float f = 3.0F;
        float g = 0.0F;
        float h = 4.0F;
        float sv1 = -1.0F;
        float sv2 = -1.0F;
        float ssmin = -1.0F;
        float ssmax = -1.0F;
        float snr = -1.0F;
        float thr = -1.0F;
        int info = -1;

        slasv3_(&f, &g, &h, &sv1, &sv2, &ssmin, &ssmax, &snr, &thr, &info);

        ASSERT_EQ_INT(0, info, "slasv3_ off-diagonal case info");
        ASSERT_EQ_FLT(ssmax, 5.0F, 1.0E-6F, "slasv3_ off-diagonal case ssmax");
        ASSERT_EQ_FLT(ssmin, 0.0F, 1.0E-6F, "slasv3_ off-diagonal case ssmin");
        ASSERT_EQ_FLT(sv1, 5.0F, 1.0E-6F, "slasv3_ off-diagonal case sv1");
        ASSERT_EQ_FLT(sv2, 0.0F, 1.0E-6F, "slasv3_ off-diagonal case sv2");
        ASSERT_EQ_FLT(snr, 1.0F, 1.0E-6F, "slasv3_ off-diagonal case snr");
        ASSERT_EQ_FLT(thr, -0.92729521F, 1.0E-6F, "slasv3_ off-diagonal case thr");
    }
}

int main(void) {
    srand(42);
    test_slasv3_basic();
    print_test_summary("slasv3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
