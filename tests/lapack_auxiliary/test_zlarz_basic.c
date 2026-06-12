/* Tests for zlarz_ */
#include "../test_common.h"

extern void zlarz_(char *side, int *m, int *n, int *l, double _Complex *v, int *incv, double _Complex *tau,
                   double _Complex *c, int *ldc, double _Complex *work);

static void test_zlarz_applies_left_reflector(void) {
    TEST_SUITE("zlarz_ basic");
    TEST_CASE("Applies a complex left reflector with conjugation");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        double _Complex v[1] = {cset(1.0, 1.0)};
        double _Complex tau = cset(0.5, 0.25);
        double _Complex c[4] = {cset(1.0, 0.0), cset(3.0, 2.0), cset(2.0, -1.0), cset(-1.0, 4.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        zlarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(cabs(work[0] - cset(6.0, -1.0)), 0.0, 1.0e-12, "zlarz_ computes the first left work entry");
        ASSERT_EQ_DBL(cabs(work[1] - cset(5.0, 4.0)), 0.0, 1.0e-12, "zlarz_ computes the second left work entry");
        ASSERT_EQ_DBL(cabs(c[0] - cset(-2.25, -1.0)), 0.0, 1.0e-12, "zlarz_ updates the first-row first-column entry");
        ASSERT_EQ_DBL(cabs(c[1] - cset(0.75, -2.25)), 0.0, 1.0e-12,
                      "zlarz_ updates the trailing-row first-column entry");
        ASSERT_EQ_DBL(cabs(c[2] - cset(0.5, -4.25)), 0.0, 1.0e-12, "zlarz_ updates the first-row second-column entry");
        ASSERT_EQ_DBL(cabs(c[3] - cset(0.75, -0.75)), 0.0, 1.0e-12,
                      "zlarz_ updates the trailing-row second-column entry");
    }
}

static void test_zlarz_applies_right_reflector(void) {
    TEST_CASE("Applies a complex right reflector with conjugation");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        double _Complex v[1] = {cset(1.0, -1.0)};
        double _Complex tau = cset(0.25, 0.5);
        double _Complex c[4] = {cset(1.0, 2.0), cset(-2.0, 1.0), cset(3.0, -1.0), cset(4.0, 0.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        zlarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(cabs(work[0] - cset(3.0, -2.0)), 0.0, 1.0e-12, "zlarz_ computes the first right work entry");
        ASSERT_EQ_DBL(cabs(work[1] - cset(2.0, -3.0)), 0.0, 1.0e-12, "zlarz_ computes the second right work entry");
        ASSERT_EQ_DBL(cabs(c[0] - cset(-0.75, 1.0)), 0.0, 1.0e-12, "zlarz_ updates the first-column first-row entry");
        ASSERT_EQ_DBL(cabs(c[1] - cset(-4.0, 0.75)), 0.0, 1.0e-12, "zlarz_ updates the first-column second-row entry");
        ASSERT_EQ_DBL(cabs(c[2] - cset(2.25, -3.75)), 0.0, 1.0e-12,
                      "zlarz_ updates the trailing-column first-row entry");
        ASSERT_EQ_DBL(cabs(c[3] - cset(2.25, -2.25)), 0.0, 1.0e-12,
                      "zlarz_ updates the trailing-column second-row entry");
    }
}

static void test_zlarz_zero_tau_quick_return(void) {
    TEST_CASE("Quick return leaves the matrix unchanged when tau is zero");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        double _Complex v[1] = {cset(2.0, -1.0)};
        double _Complex tau = cset(0.0, 0.0);
        double _Complex c[4] = {cset(1.0, 1.0), cset(2.0, 2.0), cset(3.0, 3.0), cset(4.0, 4.0)};
        double _Complex work[2] = {cset(9.0, 0.0), cset(8.0, 0.0)};

        zlarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(cabs(c[0] - cset(1.0, 1.0)), 0.0, 0.0, "zlarz_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_DBL(cabs(c[3] - cset(4.0, 4.0)), 0.0, 0.0, "zlarz_ leaves c[3] unchanged on quick return");
        ASSERT_EQ_DBL(cabs(work[1] - cset(8.0, 0.0)), 0.0, 0.0, "zlarz_ leaves work[1] unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_zlarz_applies_left_reflector();
    test_zlarz_applies_right_reflector();
    test_zlarz_zero_tau_quick_return();
    print_test_summary("zlarz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
