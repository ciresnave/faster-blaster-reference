/* Individual test for srotmg_ (generate single float modified Givens rotation) */
#include "../test_common.h"
#include <stdio.h>

extern void srotmg_(float *d1, float *d2, float *x1, const float *y1, float *param);

static void test_srotmg_basic(void) {
    TEST_SUITE("srotmg_ basic");

    {
        TEST_CASE("srotmg(d1=1, d2=1, x1=3, y1=4) generates valid param flag");
        float d1 = 1.0f, d2 = 1.0f, x1 = 3.0f;
        float y1 = 4.0f;
        float param[5];
        srotmg_(&d1, &d2, &x1, &y1, param);
        /* param[0] (flag) must be -2, -1, 0, or 1 */
        ASSERT_TRUE(param[0] >= -2.0f && param[0] <= 1.0f, "srotmg flag valid: in [-2,1]");
    }

    {
        TEST_CASE("srotmg(d1=0, d2=0, x1=0, y1=0) is valid");
        float d1 = 0.0f, d2 = 0.0f, x1 = 0.0f;
        float y1 = 0.0f;
        float param[5];
        srotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_TRUE(param[0] >= -2.0f && param[0] <= 1.0f, "srotmg flag valid for zero input");
    }

    {
        TEST_CASE("srotmg(d1=1,d2=1,x1=3,y1=4) fills full matrix path deterministically");
        float d1 = 1.0F;
        float d2 = 1.0F;
        float x1 = 3.0F;
        float y1 = 4.0F;
        float param[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

        srotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_EQ_FLT(param[0], -1.0F, 1e-5F, "srotmg uses full matrix flag");
        ASSERT_EQ_FLT(d1, 5.0F, 1e-5F, "d1 becomes gamma");
        ASSERT_EQ_FLT(d2, 5.0F, 1e-5F, "d2 becomes gamma");
        ASSERT_EQ_FLT(x1, -1.8F, 1e-5F, "x1 updated from computed matrix");
        ASSERT_EQ_FLT(param[1], 0.2F, 1e-5F, "h11 == 0.2");
        ASSERT_EQ_FLT(param[2], 0.8F, 1e-5F, "h21 == 0.8");
        ASSERT_EQ_FLT(param[3], -0.6F, 1e-5F, "h12 == -0.6");
        ASSERT_EQ_FLT(param[4], 0.2F, 1e-5F, "h22 == 0.2");
    }

    {
        TEST_CASE("srotmg zero d1 takes identity boundary path");
        float d1 = 0.0F;
        float d2 = 1.0F;
        float x1 = 3.0F;
        float y1 = 4.0F;
        float param[5] = {99.0F, 0.0F, 0.0F, 0.0F, 0.0F};

        srotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_EQ_FLT(param[0], -2.0F, 1e-5F, "srotmg zero d1 returns identity flag");
        ASSERT_EQ_FLT(d1, 0.0F, 1e-5F, "d1 unchanged in zero-d1 path");
        ASSERT_EQ_FLT(d2, 1.0F, 1e-5F, "d2 unchanged in zero-d1 path");
        ASSERT_EQ_FLT(x1, 3.0F, 1e-5F, "x1 unchanged in zero-d1 path");
    }

    {
        TEST_CASE("srotmg tiny products trigger gamma underflow boundary path");
        float d1 = 1.0F;
        float d2 = 1.0F;
        float x1 = 1.0e-8F;
        float y1 = 0.0F;
        float param[5] = {99.0F, 0.0F, 0.0F, 0.0F, 0.0F};

        srotmg_(&d1, &d2, &x1, &y1, param);
        ASSERT_EQ_FLT(param[0], -2.0F, 1e-5F, "srotmg tiny gamma returns identity flag");
    }
}

int main(void) {
    srand(42);
    test_srotmg_basic();
    print_test_summary("srotmg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
