/* Test for slacnv_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slacnv_(int *n, float *v, float *w, float *cond);

static void test_slacnv_basic(void) {
    TEST_SUITE("slacnv_ basic");

    TEST_CASE("computes the ratio of Euclidean norms");
    {
        int n = 2;
        float v[2] = {3.0F, 4.0F};
        float w[2] = {6.0F, 8.0F};
        float cond = 0.0F;

        slacnv_(&n, v, w, &cond);
        ASSERT_EQ_FLT(cond, 2.0F, 1.0e-6F, "norm ratio");
    }

    TEST_CASE("zero norm input returns one");
    {
        int n = 2;
        float v[2] = {0.0F, 0.0F};
        float w[2] = {6.0F, 8.0F};
        float cond = 0.0F;

        slacnv_(&n, v, w, &cond);
        ASSERT_EQ_FLT(cond, 1.0F, 0.0F, "zero norm condition number");
    }
}

int main(void) {
    srand(42);
    test_slacnv_basic();
    print_test_summary("slacnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
