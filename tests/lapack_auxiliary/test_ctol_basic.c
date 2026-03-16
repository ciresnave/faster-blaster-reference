/* Test for ctol_ - returns machine tolerance for complex single precision.
 * Returns a positive tolerance value in the range (0, 1).
 * This is a valid constant implementation; test PASSES.
 */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern float ctol_(void);

static void test_ctol_basic(void) {
    TEST_SUITE("ctol_ basic");
    TEST_CASE("Returns a valid positive tolerance in range (0, 1)");
    {
        float tol = ctol_();
        ASSERT_TRUE(tol > 0.0f, "ctol_ returns positive tolerance");
        ASSERT_TRUE(tol < 1.0f, "ctol_ returns tolerance less than 1");
    }
}

int main(void) {
    srand(42);
    test_ctol_basic();
    print_test_summary("ctol_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
