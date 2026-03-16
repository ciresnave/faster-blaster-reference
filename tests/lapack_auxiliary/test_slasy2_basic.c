/* Test for slasy2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasy2_(float *a, float *b, float *c, float *rt1, float *rt2);

static void test_slasy2_basic(void) {
    TEST_SUITE("slasy2_ basic");
    TEST_CASE("Computes distinct eigenvalues for non-trivial input (fails if stub)");
    {
        /* 2x2 matrix [[2,1],[1,2]]: eigenvalues are 1 and 3 */
        /* Stub sets rt1=a=2, rt2=c=2 => |rt1-rt2|=0, test fails */
        float a = 2.0f, b = 1.0f, c = 2.0f;
        float rt1 = 0.0f, rt2 = 0.0f;
        slasy2_(&a, &b, &c, &rt1, &rt2);
        float diff = rt1 > rt2 ? rt1 - rt2 : rt2 - rt1;
        ASSERT_TRUE(diff > 0.5f, "slasy2_ computes distinct eigenvalues (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_slasy2_basic();
    print_test_summary("slasy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
