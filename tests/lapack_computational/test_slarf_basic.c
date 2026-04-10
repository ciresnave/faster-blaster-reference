/* Tests for slarf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarf_(const char *side, const int *m, const int *n, const float *v, const int *incv, const float *tau, float *c, const int *ldc, float *work);

static void test_slarf_basic(void) {
    TEST_SUITE("slarf_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        int m = 0;
        int n = 0;
        int incv = 1;
        int ldc = 1;
        float tau = 1.0F;

        slarf_(&side, &m, &n, NULL, &incv, &tau, NULL, &ldc, NULL);
        ASSERT_TRUE(1, "slarf_ quick return");
    }

    TEST_CASE("Apply left reflector");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        float v[2] = {1.0F, 0.0F};
        float tau = 1.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};

        slarf_(&side, &m, &n, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-6F, "slarf left c00");
        ASSERT_EQ_FLT(c[1], 2.0F, 1.0e-6F, "slarf left c10");
        ASSERT_EQ_FLT(c[2], 0.0F, 1.0e-6F, "slarf left c01");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "slarf left c11");
    }

    TEST_CASE("Apply right reflector and tau zero");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        float v[2] = {1.0F, 0.0F};
        float tau = 1.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};
        float unchanged[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float zero_tau = 0.0F;

        slarf_(&side, &m, &n, v, &incv, &tau, c, &ldc, work);
        slarf_(&side, &m, &n, v, &incv, &zero_tau, unchanged, &ldc, work);

        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-6F, "slarf right c00");
        ASSERT_EQ_FLT(c[1], 0.0F, 1.0e-6F, "slarf right c10");
        ASSERT_EQ_FLT(c[2], 3.0F, 1.0e-6F, "slarf right c01");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "slarf right c11");
        ASSERT_EQ_FLT(unchanged[0], 5.0F, 1.0e-6F, "slarf tau zero c00");
        ASSERT_EQ_FLT(unchanged[1], 6.0F, 1.0e-6F, "slarf tau zero c10");
        ASSERT_EQ_FLT(unchanged[2], 7.0F, 1.0e-6F, "slarf tau zero c01");
        ASSERT_EQ_FLT(unchanged[3], 8.0F, 1.0e-6F, "slarf tau zero c11");
    }
}

int main(void) {
    srand(42);
    test_slarf_basic();
    print_test_summary("slarf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
