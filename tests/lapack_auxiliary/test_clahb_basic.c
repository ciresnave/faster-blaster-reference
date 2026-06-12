/* Test for clahb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void clahb_(int *n, int *kd, float *ab, int *ldab);

static void test_clahb_basic(void) {
    TEST_SUITE("clahb_ basic");

    TEST_CASE("zeros the imaginary part of each stored diagonal entry");
    {
        int n = 3;
        int kd = 1;
        int ldab = 3;
        float ab[18] = {9.0F, 8.0F, 7.0F, 6.0F, 5.0F, 4.0F, 1.0F, 2.0F, 3.0F,
                        4.0F, 5.0F, 6.0F, 8.0F, 7.0F, 6.0F, 5.0F, 4.0F, 3.0F};

        clahb_(&n, &kd, ab, &ldab);
        ASSERT_EQ_FLT(ab[3], 0.0F, 0.0F, "diag 0 imag");
        ASSERT_EQ_FLT(ab[9], 0.0F, 0.0F, "diag 1 imag");
        ASSERT_EQ_FLT(ab[15], 0.0F, 0.0F, "diag 2 imag");
        ASSERT_EQ_FLT(ab[1], 8.0F, 0.0F, "off-diagonal imag preserved");
        ASSERT_EQ_FLT(ab[0], 9.0F, 0.0F, "off-diagonal real preserved");
    }

    TEST_CASE("zero size leaves storage unchanged");
    {
        int n = 0;
        int kd = 0;
        int ldab = 1;
        float ab[2] = {8.0F, 9.0F};

        clahb_(&n, &kd, ab, &ldab);
        ASSERT_EQ_FLT(ab[0], 8.0F, 0.0F, "quick return real");
        ASSERT_EQ_FLT(ab[1], 9.0F, 0.0F, "quick return imag");
    }
}

int main(void) {
    srand(42);
    test_clahb_basic();
    print_test_summary("clahb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
