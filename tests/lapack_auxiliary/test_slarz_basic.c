/* Tests for slarz_ */
#include "../test_common.h"

extern void slarz_(char *side, int *m, int *n, int *l, float *v, int *incv, float *tau, float *c, int *ldc, float *work);

static void test_slarz_applies_left_reflector(void) {
    TEST_SUITE("slarz_ basic");
    TEST_CASE("Applies a left reflector to the first and trailing rows");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        float v[1] = {2.0F};
        float tau = 0.5F;
        float c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};

        slarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(work[0], 7.0F, 1.0e-6F, "slarz_ computes the first left work entry");
        ASSERT_EQ_FLT(work[1], 10.0F, 1.0e-6F, "slarz_ computes the second left work entry");
        ASSERT_EQ_FLT(c[0], -2.5F, 1.0e-6F, "slarz_ updates the first-row first-column entry");
        ASSERT_EQ_FLT(c[1], -4.0F, 1.0e-6F, "slarz_ updates the trailing-row first-column entry");
        ASSERT_EQ_FLT(c[2], -3.0F, 1.0e-6F, "slarz_ updates the first-row second-column entry");
        ASSERT_EQ_FLT(c[3], -6.0F, 1.0e-6F, "slarz_ updates the trailing-row second-column entry");
    }
}

static void test_slarz_applies_right_reflector(void) {
    TEST_CASE("Applies a right reflector to the first and trailing columns");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        float v[1] = {3.0F};
        float tau = 0.25F;
        float c[4] = {1.0F, 4.0F, 2.0F, 5.0F};
        float work[2] = {0.0F, 0.0F};

        slarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(work[0], 7.0F, 1.0e-6F, "slarz_ computes the first right work entry");
        ASSERT_EQ_FLT(work[1], 19.0F, 1.0e-6F, "slarz_ computes the second right work entry");
        ASSERT_EQ_FLT(c[0], -0.75F, 1.0e-6F, "slarz_ updates the first-column first-row entry");
        ASSERT_EQ_FLT(c[1], -0.75F, 1.0e-6F, "slarz_ updates the first-column second-row entry");
        ASSERT_EQ_FLT(c[2], -3.25F, 1.0e-6F, "slarz_ updates the trailing-column first-row entry");
        ASSERT_EQ_FLT(c[3], -9.25F, 1.0e-6F, "slarz_ updates the trailing-column second-row entry");
    }
}

static void test_slarz_zero_tau_quick_return(void) {
    TEST_CASE("Quick return leaves the matrix unchanged when tau is zero");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        float v[1] = {4.0F};
        float tau = 0.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {9.0F, 8.0F};

        slarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(c[0], 1.0F, 0.0F, "slarz_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_FLT(c[3], 4.0F, 0.0F, "slarz_ leaves c[3] unchanged on quick return");
        ASSERT_EQ_FLT(work[0], 9.0F, 0.0F, "slarz_ leaves work[0] unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_slarz_applies_left_reflector();
    test_slarz_applies_right_reflector();
    test_slarz_zero_tau_quick_return();
    print_test_summary("slarz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
