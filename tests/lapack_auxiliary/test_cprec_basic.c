/* Test for cprec_ - returns machine epsilon for complex single precision.
 * Returns FLT_EPSILON (approx 1.19e-7), the machine epsilon for float.
 * This is a valid constant implementation; test PASSES.
 */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>
#include <float.h>

extern float cprec_(void);

static void test_cprec_basic(void) {
    TEST_SUITE("cprec_ basic");
    TEST_CASE("Returns a valid machine precision (FLT_EPSILON)");
    {
        float prec = cprec_();
        ASSERT_TRUE(prec > 0.0f, "cprec_ returns positive epsilon");
        ASSERT_TRUE(prec < 1.0f, "cprec_ returns epsilon less than 1");
        ASSERT_TRUE(prec <= FLT_EPSILON, "cprec_ returns at most FLT_EPSILON");
    }
}

int main(void) {
    srand(42);
    test_cprec_basic();
    print_test_summary("cprec_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
