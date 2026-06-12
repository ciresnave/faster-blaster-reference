/* Test for cbase_ */
#include "../test_common.h"
#include <float.h>
#include <stdlib.h>

extern float cbase_(void);

static void test_cbase_basic(void) {
    TEST_SUITE("cbase_ basic");

    TEST_CASE("returns the floating-point radix as a float");
    {
        float value = cbase_();

        ASSERT_EQ_FLT(value, (float)FLT_RADIX, 0.0F, "cbase value");
    }

    TEST_CASE("is repeatable across calls");
    {
        float first = cbase_();
        float second = cbase_();

        ASSERT_EQ_FLT(first, second, 0.0F, "repeatable radix");
    }
}

int main(void) {
    srand(42);
    test_cbase_basic();
    print_test_summary("cbase_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}