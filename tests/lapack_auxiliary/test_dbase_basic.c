/* Test for dbase_ */
#include "../test_common.h"
#include <float.h>
#include <stdlib.h>

extern double dbase_(void);

static void test_dbase_basic(void) {
    TEST_SUITE("dbase_ basic");

    TEST_CASE("returns the floating-point radix as a double");
    {
        double value = dbase_();

        ASSERT_EQ_DBL(value, (double)FLT_RADIX, 0.0, "dbase value");
    }

    TEST_CASE("is repeatable across calls");
    {
        double first = dbase_();
        double second = dbase_();

        ASSERT_EQ_DBL(first, second, 0.0, "repeatable radix");
    }
}

int main(void) {
    srand(42);
    test_dbase_basic();
    print_test_summary("dbase_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}