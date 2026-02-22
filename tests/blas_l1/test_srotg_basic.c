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
}

int main(void) {
    srand(42);
    test_srotg_basic();
    print_test_summary("srotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
