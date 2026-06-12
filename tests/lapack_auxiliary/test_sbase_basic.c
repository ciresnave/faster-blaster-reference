/* Test for sbase_ */
#include "../test_common.h"
#include <stdlib.h>

extern void sbase_(float *x, int *ibase, float *fbase);

static void test_sbase_basic(void) {
    TEST_SUITE("sbase_ basic");

    TEST_CASE("zero input sets the default radix outputs");
    {
        float x = 0.0F;
        int ibase = -1;
        float fbase = -1.0F;

        sbase_(&x, &ibase, &fbase);

        ASSERT_EQ_INT(ibase, 2, "ibase for zero input");
        ASSERT_EQ_FLT(fbase, 2.0F, 0.0F, "fbase for zero input");
    }

    TEST_CASE("negative zero follows the same zero-input path");
    {
        float x = -0.0F;
        int ibase = 99;
        float fbase = 99.0F;

        sbase_(&x, &ibase, &fbase);

        ASSERT_EQ_INT(ibase, 2, "ibase for negative zero");
        ASSERT_EQ_FLT(fbase, 2.0F, 0.0F, "fbase for negative zero");
    }
}

int main(void) {
    srand(42);
    test_sbase_basic();
    print_test_summary("sbase_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
