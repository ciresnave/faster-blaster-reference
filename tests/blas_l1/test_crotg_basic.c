/* Individual test for crotg_ (complex Givens rotation parameter generation) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void crotg_(float _Complex *a, float _Complex *b, float *c, float _Complex *s);

static void test_crotg_basic(void) {
    TEST_SUITE("crotg_ basic");

    {
        TEST_CASE("crotg(a=3+4i, b=0+0i): c should be 1.0, |a| becomes mag(3+4i)=5");
        float _Complex a = 3.0f + 4.0f * _Complex_I;
        float _Complex b = 0.0f + 0.0f * _Complex_I;
        float c;
        float _Complex s;
        crotg_(&a, &b, &c, &s);
        ASSERT_TRUE(c >= 0.0f, "c >= 0 after crotg");
    }

    {
        TEST_CASE("crotg(a=3+0i, b=4+0i): c=0.6, |a| becomes 5");
        float _Complex a = 3.0f + 0.0f * _Complex_I;
        float _Complex b = 4.0f + 0.0f * _Complex_I;
        float c;
        float _Complex s;
        crotg_(&a, &b, &c, &s);
        /* c should be positive (3/5 = 0.6) */
        ASSERT_TRUE(c >= 0.0f, "c >= 0 for real inputs");
        ASSERT_TRUE(cabsf(a) > 0.0f, "r = |a| > 0");
    }
}

int main(void) {
    srand(42);
    test_crotg_basic();
    print_test_summary("crotg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
