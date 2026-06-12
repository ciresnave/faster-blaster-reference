/* Individual test for srotg_ (generate single float Givens rotation parameters) */
#include "../test_common.h"
#include <stdio.h>

extern void srotg_(float *sa, float *sb, float *c, float *s);

static void test_srotg_basic(void) {
    TEST_SUITE("srotg_ basic");

    {
        TEST_CASE("srotg(a=3, b=4) -> r=5, c=0.6, s=0.8");
        float sa = 3.0f, sb = 4.0f, c, s;
        srotg_(&sa, &sb, &c, &s);
        /* After call, sa contains r = sqrt(3^2+4^2) = 5 */
        ASSERT_EQ_FLT(sa, 5.0f, 1e-5f, "r == 5.0f");
        ASSERT_EQ_FLT(c, 0.6f, 1e-5f, "c == 0.6f");
        ASSERT_EQ_FLT(s, 0.8f, 1e-5f, "s == 0.8f");
    }

    {
        TEST_CASE("srotg(a=0, b=5) -> c=0, |s|=1");
        float sa = 0.0f, sb = 5.0f, c, s;
        srotg_(&sa, &sb, &c, &s);
        ASSERT_EQ_FLT(c, 0.0f, 1e-5f, "c == 0.0f when a=0");
    }

    {
        TEST_CASE("zero second input returns identity rotation and absolute first magnitude");
        float sa = -3.0F;
        float sb = 0.0F;
        float c = -1.0F;
        float s = -1.0F;

        srotg_(&sa, &sb, &c, &s);
        ASSERT_EQ_FLT(sa, 3.0F, 1e-5F, "r == |a| when b=0");
        ASSERT_EQ_FLT(sb, 0.0F, 1e-5F, "z == 0 when b=0");
        ASSERT_EQ_FLT(c, 1.0F, 1e-5F, "c == 1 when b=0");
        ASSERT_EQ_FLT(s, 0.0F, 1e-5F, "s == 0 when b=0");
    }

    {
        TEST_CASE("zero first input with negative second input returns negative sine");
        float sa = 0.0F;
        float sb = -5.0F;
        float c = 2.0F;
        float s = 2.0F;

        srotg_(&sa, &sb, &c, &s);
        ASSERT_EQ_FLT(sa, 5.0F, 1e-5F, "r == |b| when a=0");
        ASSERT_EQ_FLT(sb, 1.0F, 1e-5F, "z == 1 when a=0 branch is taken");
        ASSERT_EQ_FLT(c, 0.0F, 1e-5F, "c == 0 when a=0");
        ASSERT_EQ_FLT(s, -1.0F, 1e-5F, "s == -1 when b is negative");
    }

    {
        TEST_CASE("larger second magnitude with negative first input uses g-dominant branch");
        float sa = -3.0F;
        float sb = 4.0F;
        float c = 0.0F;
        float s = 0.0F;

        srotg_(&sa, &sb, &c, &s);
        ASSERT_EQ_FLT(sa, 5.0F, 1e-5F, "r == 5 in g-dominant branch");
        ASSERT_EQ_FLT(sb, -0.8F, 1e-5F, "z == -s when a is negative in g-dominant branch");
        ASSERT_EQ_FLT(c, -0.6F, 1e-5F, "c == -0.6 in g-dominant branch");
        ASSERT_EQ_FLT(s, 0.8F, 1e-5F, "s == 0.8 in g-dominant branch");
    }
}

int main(void) {
    srand(42);
    test_srotg_basic();
    print_test_summary("srotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
