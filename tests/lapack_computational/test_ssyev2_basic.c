/* Test for ssyev2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ssyev2_(const float *a, const float *b, const float *c, float *w1, float *w2, float *cs1, float *sn1, int *info);

static void test_ssyev2_basic(void) {
    TEST_SUITE("ssyev2_ basic");

    TEST_CASE("zero matrix returns repeated zero eigenvalues and unit axis vector");
    {
        float a = 0.0F;
        float b = 0.0F;
        float c = 0.0F;
        float w1 = -1.0F;
        float w2 = -1.0F;
        float cs1 = -1.0F;
        float sn1 = -1.0F;
        int info = -1;

        ssyev2_(&a, &b, &c, &w1, &w2, &cs1, &sn1, &info);

        ASSERT_EQ_INT(0, info, "ssyev2_ zero info");
        ASSERT_EQ_FLT(0.0F, w1, 0.0F, "ssyev2_ zero w1");
        ASSERT_EQ_FLT(0.0F, w2, 0.0F, "ssyev2_ zero w2");
        ASSERT_EQ_FLT(1.0F, cs1, 0.0F, "ssyev2_ zero cs1");
        ASSERT_EQ_FLT(0.0F, sn1, 0.0F, "ssyev2_ zero sn1");
    }

    TEST_CASE("diagonal matrix orders eigenvalues descending and uses diagonal-difference branch");
    {
        float a = 1.0F;
        float b = 0.0F;
        float c = 4.0F;
        float w1 = -1.0F;
        float w2 = -1.0F;
        float cs1 = 0.0F;
        float sn1 = 1.0F;
        int info = -1;

        ssyev2_(&a, &b, &c, &w1, &w2, &cs1, &sn1, &info);

        ASSERT_EQ_INT(0, info, "ssyev2_ diagonal info");
        ASSERT_EQ_FLT(4.0F, w1, 1.0e-6F, "ssyev2_ diagonal w1");
        ASSERT_EQ_FLT(1.0F, w2, 1.0e-6F, "ssyev2_ diagonal w2");
        ASSERT_EQ_FLT(-1.0F, cs1, 1.0e-6F, "ssyev2_ diagonal cs1");
        ASSERT_EQ_FLT(0.0F, sn1, 1.0e-6F, "ssyev2_ diagonal sn1");
    }

    TEST_CASE("off-diagonal matrix computes symmetric eigenpair rotation");
    {
        float a = 2.0F;
        float b = 1.0F;
        float c = 2.0F;
        float w1 = -1.0F;
        float w2 = -1.0F;
        float cs1 = 0.0F;
        float sn1 = 0.0F;
        int info = -1;

        ssyev2_(&a, &b, &c, &w1, &w2, &cs1, &sn1, &info);

        ASSERT_EQ_INT(0, info, "ssyev2_ offdiag info");
        ASSERT_EQ_FLT(3.0F, w1, 1.0e-6F, "ssyev2_ offdiag w1");
        ASSERT_EQ_FLT(1.0F, w2, 1.0e-6F, "ssyev2_ offdiag w2");
        ASSERT_EQ_FLT(0.70710678F, cs1, 1.0e-6F, "ssyev2_ offdiag cs1");
        ASSERT_EQ_FLT(-0.70710678F, sn1, 1.0e-6F, "ssyev2_ offdiag sn1");
    }
}

int main(void) {
    srand(42);
    test_ssyev2_basic();
    print_test_summary("ssyev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
