/* Tests for zlarzb_ */
#include "../test_common.h"

extern void zlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                    double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc,
                    double _Complex *work, int *ldwork);

static void test_zlarzb_applies_left_block_reflector(void) {
    TEST_SUITE("zlarzb_ basic");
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
        double _Complex v[2] = {cset(1.0, 1.0), cset(2.0, -1.0)};
        double _Complex t[4] = {cset(1.0, 1.0), cset(2.0, -1.0), cset(0.0, 0.0), cset(3.0, 2.0)};
        double _Complex c[6] = {cset(1.0, 0.0), cset(2.0, 1.0),  cset(3.0, -2.0),
                                cset(0.0, 1.0), cset(-1.0, 2.0), cset(4.0, 1.0)};
        double _Complex work[4] = {0.0, 0.0, 0.0, 0.0};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(work[0] - cset(-3.0, -7.0)), 0.0, 1.0e-12, "zlarzb_ computes the first left work entry");
        ASSERT_EQ_DBL(cabs(work[1] - cset(3.0, -7.0)), 0.0, 1.0e-12, "zlarzb_ computes the second left work entry");
        ASSERT_EQ_DBL(cabs(work[2] - cset(39.0, -28.0)), 0.0, 1.0e-12, "zlarzb_ computes the third left work entry");
        ASSERT_EQ_DBL(cabs(work[3] - cset(46.0, 13.0)), 0.0, 1.0e-12, "zlarzb_ computes the fourth left work entry");
        ASSERT_EQ_DBL(cabs(c[0] - cset(4.0, 7.0)), 0.0, 1.0e-12, "zlarzb_ updates the first-column first-row entry");
        ASSERT_EQ_DBL(cabs(c[1] - cset(-37.0, 29.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the first-column second-row entry");
        ASSERT_EQ_DBL(cabs(c[2] - cset(-51.0, 103.0)), 0.0, 1.0e-11,
                      "zlarzb_ updates the first-column trailing-row entry");
        ASSERT_EQ_DBL(cabs(c[3] - cset(-3.0, 8.0)), 0.0, 1.0e-12, "zlarzb_ updates the second-column first-row entry");
        ASSERT_EQ_DBL(cabs(c[4] - cset(-47.0, -11.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the second-column second-row entry");
        ASSERT_EQ_DBL(cabs(c[5] - cset(-111.0, 25.0)), 0.0, 1.0e-11,
                      "zlarzb_ updates the second-column trailing-row entry");
    }
}

static void test_zlarzb_applies_right_block_reflector(void) {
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
        double _Complex v[2] = {cset(1.0, -1.0), cset(2.0, 2.0)};
        double _Complex t[4] = {cset(1.0, 2.0), cset(3.0, -1.0), cset(0.0, 0.0), cset(2.0, -1.0)};
        double _Complex c[6] = {cset(1.0, 1.0),  cset(2.0, -1.0), cset(3.0, 0.0),
                                cset(-1.0, 2.0), cset(2.0, -1.0), cset(4.0, 1.0)};
        double _Complex work[4] = {0.0, 0.0, 0.0, 0.0};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(work[0] - cset(6.0, 2.0)), 0.0, 1.0e-12, "zlarzb_ computes the first right work entry");
        ASSERT_EQ_DBL(cabs(work[1] - cset(15.0, 10.0)), 0.0, 1.0e-12, "zlarzb_ computes the second right work entry");
        ASSERT_EQ_DBL(cabs(work[2] - cset(24.0, -13.0)), 0.0, 1.0e-12, "zlarzb_ computes the third right work entry");
        ASSERT_EQ_DBL(cabs(work[3] - cset(39.0, 0.0)), 0.0, 1.0e-12, "zlarzb_ computes the fourth right work entry");
        ASSERT_EQ_DBL(cabs(c[0] - cset(-5.0, -1.0)), 0.0, 1.0e-12, "zlarzb_ updates the first-row first-column entry");
        ASSERT_EQ_DBL(cabs(c[1] - cset(-13.0, -11.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the second-row first-column entry");
        ASSERT_EQ_DBL(cabs(c[2] - cset(-21.0, 13.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the first-row second-column entry");
        ASSERT_EQ_DBL(cabs(c[3] - cset(-40.0, 2.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the second-row second-column entry");
        ASSERT_EQ_DBL(cabs(c[4] - cset(-24.0, 65.0)), 0.0, 1.0e-11,
                      "zlarzb_ updates the first-row trailing-column entry");
        ASSERT_EQ_DBL(cabs(c[5] - cset(-79.0, 54.0)), 0.0, 1.0e-11,
                      "zlarzb_ updates the second-row trailing-column entry");
    }
}

static void test_zlarzb_quick_return_on_zero_columns(void) {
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
        double _Complex v[1] = {cset(9.0, 1.0)};
        double _Complex t[1] = {cset(8.0, -2.0)};
        double _Complex c[2] = {cset(7.0, 3.0), cset(6.0, -4.0)};
        double _Complex work[1] = {cset(5.0, 2.0)};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(c[0] - cset(7.0, 3.0)), 0.0, 0.0, "zlarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_DBL(cabs(c[1] - cset(6.0, -4.0)), 0.0, 0.0, "zlarzb_ leaves c[1] unchanged on quick return");
        ASSERT_EQ_DBL(cabs(work[0] - cset(5.0, 2.0)), 0.0, 0.0, "zlarzb_ leaves work unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_zlarzb_applies_left_block_reflector();
    test_zlarzb_applies_right_block_reflector();
    test_zlarzb_quick_return_on_zero_columns();
    print_test_summary("zlarzb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
