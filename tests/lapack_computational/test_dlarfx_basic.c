/* Tests for dlarfx_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarfx_(const char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc, double *work, int *info);

static void test_dlarfx_basic(void) {
    TEST_SUITE("dlarfx_ basic");

    TEST_CASE("Left reflector matches dlarf behavior");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int ldc = 2;
        int info = -1;
        double v[2] = {1.0, 0.0};
        double tau = 1.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {0.0, 0.0};

        dlarfx_(&side, &m, &n, v, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "dlarfx left info");
        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarfx left c00");
        ASSERT_EQ_DBL(c[1], 2.0, 1.0e-12, "dlarfx left c10");
        ASSERT_EQ_DBL(c[2], 0.0, 1.0e-12, "dlarfx left c01");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dlarfx left c11");
    }

    TEST_CASE("Right reflector and zero tau");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int ldc = 2;
        int info = -1;
        double v[2] = {1.0, 0.0};
        double tau = 1.0;
        double zero_tau = 0.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double unchanged[4] = {5.0, 6.0, 7.0, 8.0};
        double work[2] = {0.0, 0.0};

        dlarfx_(&side, &m, &n, v, &tau, c, &ldc, work, &info);
        ASSERT_EQ_INT(0, info, "dlarfx right info");
        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarfx right c00");
        ASSERT_EQ_DBL(c[1], 0.0, 1.0e-12, "dlarfx right c10");
        ASSERT_EQ_DBL(c[2], 3.0, 1.0e-12, "dlarfx right c01");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dlarfx right c11");

        info = -1;
        dlarfx_(&side, &m, &n, v, &zero_tau, unchanged, &ldc, work, &info);
        ASSERT_EQ_INT(0, info, "dlarfx zero tau info");
        ASSERT_EQ_DBL(unchanged[0], 5.0, 1.0e-12, "dlarfx zero tau c00");
        ASSERT_EQ_DBL(unchanged[1], 6.0, 1.0e-12, "dlarfx zero tau c10");
        ASSERT_EQ_DBL(unchanged[2], 7.0, 1.0e-12, "dlarfx zero tau c01");
        ASSERT_EQ_DBL(unchanged[3], 8.0, 1.0e-12, "dlarfx zero tau c11");
    }

    TEST_CASE("Invalid arguments report info");
    {
        char invalid_side = 'N';
        char side = 'L';
        int m = 2;
        int n = 2;
        int bad_ldc = 1;
        int info = 0;
        double v[2] = {1.0, 0.0};
        double tau = 1.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {0.0, 0.0};

        dlarfx_(&invalid_side, &m, &n, v, &tau, c, &bad_ldc, work, &info);
        ASSERT_EQ_INT(-1, info, "dlarfx invalid side info");

        info = 0;
        dlarfx_(&side, &m, &n, v, &tau, c, &bad_ldc, work, &info);
        ASSERT_EQ_INT(-7, info, "dlarfx bad ldc info");
    }
}

int main(void) {
    srand(42);
    test_dlarfx_basic();
    print_test_summary("dlarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
