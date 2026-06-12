/* Test for snstb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void snstb_(int *n, int *kd, float *ab, int *ldab, float *norm);

static void test_snstb_basic(void) {
    TEST_SUITE("snstb_ basic");

    TEST_CASE("computes the current band 1-norm estimate");
    {
        int n = 3;
        int kd = 1;
        int ldab = 3;
        float ab[9] = {99.0F, 2.0F, 1.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 99.0F};
        float norm = 0.0F;

        snstb_(&n, &kd, ab, &ldab, &norm);
        ASSERT_EQ_FLT(norm, 13.0F, 0.0F, "band 1-norm");
    }

    TEST_CASE("non-positive n returns zero norm");
    {
        int n = 0;
        int kd = 1;
        int ldab = 1;
        float ab[1] = {8.0F};
        float norm = 9.0F;

        snstb_(&n, &kd, ab, &ldab, &norm);
        ASSERT_EQ_FLT(norm, 0.0F, 0.0F, "zero n norm");
    }
}

int main(void) {
    srand(42);
    test_snstb_basic();
    print_test_summary("snstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
