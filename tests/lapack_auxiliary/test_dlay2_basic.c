/* Test for dlay2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlay2_(double *a, double *b, double *c, double *rt1, double *rt2);

static void test_dlay2_basic(void) {
    TEST_SUITE("dlay2_ basic");
    TEST_CASE("Computes distinct eigenvalues for non-trivial input (fails if stub)");
    {
        /* 2x2 matrix [[2,1],[1,2]]: eigenvalues are 1 and 3 */
        /* Stub sets rt1=a=2, rt2=c=2 => |rt1-rt2|=0, test fails */
        double a = 2.0, b = 1.0, c = 2.0;
        double rt1 = 0.0, rt2 = 0.0;
        dlay2_(&a, &b, &c, &rt1, &rt2);
        double diff = rt1 > rt2 ? rt1 - rt2 : rt2 - rt1;
        ASSERT_TRUE(diff > 0.5, "dlay2_ computes distinct eigenvalues (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dlay2_basic();
    print_test_summary("dlay2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
