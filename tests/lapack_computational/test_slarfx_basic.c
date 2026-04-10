/* Tests for slarfx_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarfx_(const char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc, float *work, int *info);

static void test_slarfx_basic(void) {
    TEST_SUITE("slarfx_ basic");

    TEST_CASE("Left reflector matches slarf behavior");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int ldc = 2;
        int info = -1;
        float v[2] = {1.0F, 0.0F};
        float tau = 1.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};

        slarfx_(&side, &m, &n, v, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "slarfx left info");
        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-6F, "slarfx left c00");
        ASSERT_EQ_FLT(c[1], 2.0F, 1.0e-6F, "slarfx left c10");
        ASSERT_EQ_FLT(c[2], 0.0F, 1.0e-6F, "slarfx left c01");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "slarfx left c11");
    }

    TEST_CASE("Right reflector and zero tau");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int ldc = 2;
        int info = -1;
        float v[2] = {1.0F, 0.0F};
        float tau = 1.0F;
        float zero_tau = 0.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float unchanged[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float work[2] = {0.0F, 0.0F};

        slarfx_(&side, &m, &n, v, &tau, c, &ldc, work, &info);
        ASSERT_EQ_INT(0, info, "slarfx right info");
        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-6F, "slarfx right c00");
        ASSERT_EQ_FLT(c[1], 0.0F, 1.0e-6F, "slarfx right c10");
        ASSERT_EQ_FLT(c[2], 3.0F, 1.0e-6F, "slarfx right c01");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "slarfx right c11");

        info = -1;
        slarfx_(&side, &m, &n, v, &zero_tau, unchanged, &ldc, work, &info);
        ASSERT_EQ_INT(0, info, "slarfx zero tau info");
        ASSERT_EQ_FLT(unchanged[0], 5.0F, 1.0e-6F, "slarfx zero tau c00");
        ASSERT_EQ_FLT(unchanged[1], 6.0F, 1.0e-6F, "slarfx zero tau c10");
        ASSERT_EQ_FLT(unchanged[2], 7.0F, 1.0e-6F, "slarfx zero tau c01");
        ASSERT_EQ_FLT(unchanged[3], 8.0F, 1.0e-6F, "slarfx zero tau c11");
    }

    TEST_CASE("Invalid arguments report info");
    {
        char invalid_side = 'N';
        char side = 'L';
        int m = 2;
        int n = 2;
        int bad_ldc = 1;
        int info = 0;
        float v[2] = {1.0F, 0.0F};
        float tau = 1.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};

        slarfx_(&invalid_side, &m, &n, v, &tau, c, &bad_ldc, work, &info);
        ASSERT_EQ_INT(-1, info, "slarfx invalid side info");

        info = 0;
        slarfx_(&side, &m, &n, v, &tau, c, &bad_ldc, work, &info);
        ASSERT_EQ_INT(-7, info, "slarfx bad ldc info");
    }
}

int main(void) {
    srand(42);
    test_slarfx_basic();
    print_test_summary("slarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
