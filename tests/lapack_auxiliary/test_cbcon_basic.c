/* Deterministic tests for cbcon_ref. */
#include "../test_common.h"

extern void cbcon_ref(int n, const float *scale, int m, float *cond);

static void test_cbcon_basic(void) {
    TEST_SUITE("cbcon_ref basic");

    TEST_CASE("returns max to min ratio over the inspected scale entries");
    {
        float scale[4] = {4.0F, 2.0F, 8.0F, 16.0F};
        float cond = -1.0F;

        cbcon_ref(4, scale, 3, &cond);

        ASSERT_EQ_FLT(cond, 4.0F, 1.0e-6F, "cbcon_ref uses the first min(n,m) entries");
    }

    TEST_CASE("returns large sentinel when the minimum inspected scale is non-positive");
    {
        float scale[3] = {4.0F, 0.0F, 8.0F};
        float cond = -1.0F;

        cbcon_ref(3, scale, 3, &cond);

        ASSERT_EQ_FLT(cond, 1.0e+10F, 1.0F, "cbcon_ref returns sentinel for non-positive minimum");
    }

    TEST_CASE("quick return on non-positive dimensions leaves cond unchanged");
    {
        float scale[1] = {5.0F};
        float cond_zero_n = 7.0F;
        float cond_zero_m = 9.0F;

        cbcon_ref(0, scale, 1, &cond_zero_n);
        cbcon_ref(1, scale, 0, &cond_zero_m);

        ASSERT_EQ_FLT(cond_zero_n, 7.0F, 0.0F, "cbcon_ref preserves cond when n <= 0");
        ASSERT_EQ_FLT(cond_zero_m, 9.0F, 0.0F, "cbcon_ref preserves cond when m <= 0");
    }
}

int main(void) {
    srand(42);
    test_cbcon_basic();
    print_test_summary("cbcon_ref");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}