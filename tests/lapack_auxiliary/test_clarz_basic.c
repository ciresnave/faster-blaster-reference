/* Tests for clarz_ */
#include "../test_common.h"

extern void clarz_(char *side, int *m, int *n, int *l, float _Complex *v, int *incv, float _Complex *tau,
                   float _Complex *c, int *ldc, float _Complex *work);

static void test_clarz_applies_left_reflector(void) {
    TEST_SUITE("clarz_ basic");
    TEST_CASE("Applies a complex left reflector with conjugation");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        float _Complex v[1] = {csetf(1.0F, 1.0F)};
        float _Complex tau = csetf(0.5F, 0.25F);
        float _Complex c[4] = {csetf(1.0F, 0.0F), csetf(3.0F, 2.0F), csetf(2.0F, -1.0F), csetf(-1.0F, 4.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        clarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(cabsf(work[0] - csetf(6.0F, -1.0F)), 0.0F, 1.0e-5F, "clarz_ computes the first left work entry");
        ASSERT_EQ_FLT(cabsf(work[1] - csetf(5.0F, 4.0F)), 0.0F, 1.0e-5F, "clarz_ computes the second left work entry");
        ASSERT_EQ_FLT(cabsf(c[0] - csetf(-2.25F, -1.0F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the first-row first-column entry");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(0.75F, -2.25F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the trailing-row first-column entry");
        ASSERT_EQ_FLT(cabsf(c[2] - csetf(0.5F, -4.25F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the first-row second-column entry");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(0.75F, -0.75F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the trailing-row second-column entry");
    }
}

static void test_clarz_applies_right_reflector(void) {
    TEST_CASE("Applies a complex right reflector with conjugation");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        float _Complex v[1] = {csetf(1.0F, -1.0F)};
        float _Complex tau = csetf(0.25F, 0.5F);
        float _Complex c[4] = {csetf(1.0F, 2.0F), csetf(-2.0F, 1.0F), csetf(3.0F, -1.0F), csetf(4.0F, 0.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        clarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(cabsf(work[0] - csetf(3.0F, -2.0F)), 0.0F, 1.0e-5F, "clarz_ computes the first right work entry");
        ASSERT_EQ_FLT(cabsf(work[1] - csetf(2.0F, -3.0F)), 0.0F, 1.0e-5F,
                      "clarz_ computes the second right work entry");
        ASSERT_EQ_FLT(cabsf(c[0] - csetf(-0.75F, 1.0F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the first-column first-row entry");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(-4.0F, 0.75F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the first-column second-row entry");
        ASSERT_EQ_FLT(cabsf(c[2] - csetf(2.25F, -3.75F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the trailing-column first-row entry");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(2.25F, -2.25F)), 0.0F, 1.0e-5F,
                      "clarz_ updates the trailing-column second-row entry");
    }
}

static void test_clarz_zero_tau_quick_return(void) {
    TEST_CASE("Quick return leaves the matrix unchanged when tau is zero");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int l = 1;
        int incv = 1;
        int ldc = 2;
        float _Complex v[1] = {csetf(2.0F, -1.0F)};
        float _Complex tau = csetf(0.0F, 0.0F);
        float _Complex c[4] = {csetf(1.0F, 1.0F), csetf(2.0F, 2.0F), csetf(3.0F, 3.0F), csetf(4.0F, 4.0F)};
        float _Complex work[2] = {csetf(9.0F, 0.0F), csetf(8.0F, 0.0F)};

        clarz_(&side, &m, &n, &l, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(cabsf(c[0] - csetf(1.0F, 1.0F)), 0.0F, 0.0F, "clarz_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(4.0F, 4.0F)), 0.0F, 0.0F, "clarz_ leaves c[3] unchanged on quick return");
        ASSERT_EQ_FLT(cabsf(work[0] - csetf(9.0F, 0.0F)), 0.0F, 0.0F,
                      "clarz_ leaves work[0] unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_clarz_applies_left_reflector();
    test_clarz_applies_right_reflector();
    test_clarz_zero_tau_quick_return();
    print_test_summary("clarz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
