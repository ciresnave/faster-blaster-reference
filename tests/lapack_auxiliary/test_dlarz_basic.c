/* Tests for dlarz_ */
#include "../test_common.h"

extern void dlarz_(char *side, int *m, int *n, int *l, double *v, int *incv, double *tau, double *c, int *ldc, double *work);

static void test_dlarz_applies_left_reflector(void) {
    TEST_SUITE("dlarz_ basic");
    TEST_CASE("Applies a left reflector to the first and trailing rows");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        double v[1] = {2.0};
        double tau = 0.5;
        double c[4] = {1.0, 3.0, 2.0, 4.0};
        double work[2] = {0.0, 0.0};

        dlarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(work[0], 7.0, 1.0e-12, "dlarz_ computes the first left work entry");
        ASSERT_EQ_DBL(work[1], 10.0, 1.0e-12, "dlarz_ computes the second left work entry");
        ASSERT_EQ_DBL(c[0], -2.5, 1.0e-12, "dlarz_ updates the first-row first-column entry");
        ASSERT_EQ_DBL(c[1], -4.0, 1.0e-12, "dlarz_ updates the trailing-row first-column entry");
        ASSERT_EQ_DBL(c[2], -3.0, 1.0e-12, "dlarz_ updates the first-row second-column entry");
        ASSERT_EQ_DBL(c[3], -6.0, 1.0e-12, "dlarz_ updates the trailing-row second-column entry");
    }
}

static void test_dlarz_applies_right_reflector(void) {
    TEST_CASE("Applies a right reflector to the first and trailing columns");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        double v[1] = {3.0};
        double tau = 0.25;
        double c[4] = {1.0, 4.0, 2.0, 5.0};
        double work[2] = {0.0, 0.0};

        dlarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(work[0], 7.0, 1.0e-12, "dlarz_ computes the first right work entry");
        ASSERT_EQ_DBL(work[1], 19.0, 1.0e-12, "dlarz_ computes the second right work entry");
        ASSERT_EQ_DBL(c[0], -0.75, 1.0e-12, "dlarz_ updates the first-column first-row entry");
        ASSERT_EQ_DBL(c[1], -0.75, 1.0e-12, "dlarz_ updates the first-column second-row entry");
        ASSERT_EQ_DBL(c[2], -3.25, 1.0e-12, "dlarz_ updates the trailing-column first-row entry");
        ASSERT_EQ_DBL(c[3], -9.25, 1.0e-12, "dlarz_ updates the trailing-column second-row entry");
    }
}

static void test_dlarz_zero_tau_quick_return(void) {
    TEST_CASE("Quick return leaves the matrix unchanged when tau is zero");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        double v[1] = {4.0};
        double tau = 0.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {9.0, 8.0};

        dlarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "dlarz_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_DBL(c[3], 4.0, 0.0, "dlarz_ leaves c[3] unchanged on quick return");
        ASSERT_EQ_DBL(work[1], 8.0, 0.0, "dlarz_ leaves work[1] unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_dlarz_applies_left_reflector();
    test_dlarz_applies_right_reflector();
    test_dlarz_zero_tau_quick_return();
    print_test_summary("dlarz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
