/* Tests for clarzb_ */
#include "../test_common.h"

extern void clarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                    float _Complex *v, int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc,
                    float _Complex *work, int *ldwork);

static void test_clarzb_applies_left_block_reflector(void) {
    TEST_SUITE("clarzb_ basic");
    TEST_CASE("Applies a complex left block reflector with conjugation");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'B';
        char storev = 'R';
        int m = 3;
        int n = 2;
        int k = 2;
        int l = 1;
        int ldv = 2;
        int ldt = 2;
        int ldc = 3;
        int ldwork = 2;
        float _Complex v[2] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F)};
        float _Complex t[4] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F), csetf(0.0F, 0.0F), csetf(3.0F, 2.0F)};
        float _Complex c[6] = {csetf(1.0F, 0.0F), csetf(2.0F, 1.0F),  csetf(3.0F, -2.0F),
                               csetf(0.0F, 1.0F), csetf(-1.0F, 2.0F), csetf(4.0F, 1.0F)};
        float _Complex work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(work[0] - csetf(-3.0F, -7.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ computes the first left work entry");
        ASSERT_EQ_FLT(cabsf(work[1] - csetf(3.0F, -7.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ computes the second left work entry");
        ASSERT_EQ_FLT(cabsf(work[2] - csetf(39.0F, -28.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ computes the third left work entry");
        ASSERT_EQ_FLT(cabsf(work[3] - csetf(46.0F, 13.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ computes the fourth left work entry");
        ASSERT_EQ_FLT(cabsf(c[0] - csetf(4.0F, 7.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first-column first-row entry");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(-37.0F, 29.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first-column second-row entry");
        ASSERT_EQ_FLT(cabsf(c[2] - csetf(-51.0F, 103.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the first-column trailing-row entry");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(-3.0F, 8.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second-column first-row entry");
        ASSERT_EQ_FLT(cabsf(c[4] - csetf(-47.0F, -11.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second-column second-row entry");
        ASSERT_EQ_FLT(cabsf(c[5] - csetf(-111.0F, 25.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the second-column trailing-row entry");
    }
}

static void test_clarzb_applies_right_block_reflector(void) {
    TEST_CASE("Applies a complex right block reflector with transpose form");
    {
        char side = 'R';
        char trans = 'C';
        char direct = 'B';
        char storev = 'R';
        int m = 2;
        int n = 3;
        int k = 2;
        int l = 1;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        float _Complex v[2] = {csetf(1.0F, -1.0F), csetf(2.0F, 2.0F)};
        float _Complex t[4] = {csetf(1.0F, 2.0F), csetf(3.0F, -1.0F), csetf(0.0F, 0.0F), csetf(2.0F, -1.0F)};
        float _Complex c[6] = {csetf(1.0F, 1.0F),  csetf(2.0F, -1.0F), csetf(3.0F, 0.0F),
                               csetf(-1.0F, 2.0F), csetf(2.0F, -1.0F), csetf(4.0F, 1.0F)};
        float _Complex work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(work[0] - csetf(6.0F, 2.0F)), 0.0F, 1.0e-5F, "clarzb_ computes the first right work entry");
        ASSERT_EQ_FLT(cabsf(work[1] - csetf(15.0F, 10.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ computes the second right work entry");
        ASSERT_EQ_FLT(cabsf(work[2] - csetf(24.0F, -13.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ computes the third right work entry");
        ASSERT_EQ_FLT(cabsf(work[3] - csetf(39.0F, 0.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ computes the fourth right work entry");
        ASSERT_EQ_FLT(cabsf(c[0] - csetf(-5.0F, -1.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first-row first-column entry");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(-13.0F, -11.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second-row first-column entry");
        ASSERT_EQ_FLT(cabsf(c[2] - csetf(-21.0F, 13.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first-row second-column entry");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(-40.0F, 2.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second-row second-column entry");
        ASSERT_EQ_FLT(cabsf(c[4] - csetf(-24.0F, 65.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the first-row trailing-column entry");
        ASSERT_EQ_FLT(cabsf(c[5] - csetf(-79.0F, 54.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the second-row trailing-column entry");
    }
}

static void test_clarzb_quick_return_on_zero_columns(void) {
    TEST_CASE("Quick return leaves inputs unchanged when n is zero");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'B';
        char storev = 'R';
        int m = 2;
        int n = 0;
        int k = 1;
        int l = 0;
        int ldv = 1;
        int ldt = 1;
        int ldc = 2;
        int ldwork = 1;
        float _Complex v[1] = {csetf(9.0F, 1.0F)};
        float _Complex t[1] = {csetf(8.0F, -2.0F)};
        float _Complex c[2] = {csetf(7.0F, 3.0F), csetf(6.0F, -4.0F)};
        float _Complex work[1] = {csetf(5.0F, 2.0F)};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(c[0] - csetf(7.0F, 3.0F)), 0.0F, 0.0F, "clarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(6.0F, -4.0F)), 0.0F, 0.0F, "clarzb_ leaves c[1] unchanged on quick return");
        ASSERT_EQ_FLT(cabsf(work[0] - csetf(5.0F, 2.0F)), 0.0F, 0.0F, "clarzb_ leaves work unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_clarzb_applies_left_block_reflector();
    test_clarzb_applies_right_block_reflector();
    test_clarzb_quick_return_on_zero_columns();
    print_test_summary("clarzb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
