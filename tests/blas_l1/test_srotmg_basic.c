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
}

int main(void) {
    srand(42);
    test_srotmg_basic();
    print_test_summary("srotmg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
