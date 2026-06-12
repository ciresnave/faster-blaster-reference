/* Test for sdetnrm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void sdetnrm_(float *det, float *base, int *exp);

static void test_sdetnrm_basic(void) {
    TEST_SUITE("sdetnrm_ basic");

    TEST_CASE("normalizes positive and negative determinants to mantissa and exponent");
    {
        float det = 12.0F;
        float base = 0.0F;
        int exp = 0;

        sdetnrm_(&det, &base, &exp);
        ASSERT_EQ_FLT(base, 1.5F, 1.0e-6F, "positive base");
        ASSERT_EQ_INT(exp, 3, "positive exponent");

        det = -0.75F;
        sdetnrm_(&det, &base, &exp);
        ASSERT_EQ_FLT(base, -1.5F, 1.0e-6F, "negative base");
        ASSERT_EQ_INT(exp, -1, "negative exponent");
    }

    TEST_CASE("zero determinant returns neutral normalization");
    {
        float det = 0.0F;
        float base = 9.0F;
        int exp = 7;

        sdetnrm_(&det, &base, &exp);
        ASSERT_EQ_FLT(base, 1.0F, 0.0F, "zero base");
        ASSERT_EQ_INT(exp, 0, "zero exponent");
    }
}

int main(void) {
    srand(42);
    test_sdetnrm_basic();
    print_test_summary("sdetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
