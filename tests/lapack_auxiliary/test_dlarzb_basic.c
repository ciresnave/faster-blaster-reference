/* Tests for dlarzb_ */
#include "../test_common.h"

extern void dlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, double *v,
                    int *ldv, double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork);

static void test_dlarzb_applies_left_block_reflector(void) {
    TEST_SUITE("dlarzb_ basic");
    TEST_CASE("Applies a left block reflector with transpose form");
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
        double v[2] = {2.0, 3.0};
        double t[4] = {1.0, 4.0, 0.0, 5.0};
        double c[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(work[0], 7.0, 1.0e-12, "dlarzb_ computes the first left work entry");
        ASSERT_EQ_DBL(work[1], 16.0, 1.0e-12, "dlarzb_ computes the second left work entry");
        ASSERT_EQ_DBL(work[2], 83.0, 1.0e-12, "dlarzb_ computes the third left work entry");
        ASSERT_EQ_DBL(work[3], 179.0, 1.0e-12, "dlarzb_ computes the fourth left work entry");
        ASSERT_EQ_DBL(c[0], -6.0, 1.0e-12, "dlarzb_ updates the first-column first-row entry");
        ASSERT_EQ_DBL(c[1], -81.0, 1.0e-12, "dlarzb_ updates the first-column second-row entry");
        ASSERT_EQ_DBL(c[2], -260.0, 1.0e-12, "dlarzb_ updates the first-column trailing-row entry");
        ASSERT_EQ_DBL(c[3], -12.0, 1.0e-12, "dlarzb_ updates the second-column first-row entry");
        ASSERT_EQ_DBL(c[4], -174.0, 1.0e-12, "dlarzb_ updates the second-column second-row entry");
        ASSERT_EQ_DBL(c[5], -563.0, 1.0e-12, "dlarzb_ updates the second-column trailing-row entry");
    }
}

static void test_dlarzb_applies_right_block_reflector(void) {
    TEST_CASE("Applies a right block reflector with explicit transpose");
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
        double v[2] = {7.0, 8.0};
        double t[4] = {1.0, 2.0, 0.0, 3.0};
        double c[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(work[0], 36.0, 1.0e-12, "dlarzb_ computes the first right work entry");
        ASSERT_EQ_DBL(work[1], 44.0, 1.0e-12, "dlarzb_ computes the second right work entry");
        ASSERT_EQ_DBL(work[2], 201.0, 1.0e-12, "dlarzb_ computes the third right work entry");
        ASSERT_EQ_DBL(work[3], 244.0, 1.0e-12, "dlarzb_ computes the fourth right work entry");
        ASSERT_EQ_DBL(c[0], -35.0, 1.0e-12, "dlarzb_ updates the first-row first-column entry");
        ASSERT_EQ_DBL(c[1], -42.0, 1.0e-12, "dlarzb_ updates the second-row first-column entry");
        ASSERT_EQ_DBL(c[2], -198.0, 1.0e-12, "dlarzb_ updates the first-row second-column entry");
        ASSERT_EQ_DBL(c[3], -240.0, 1.0e-12, "dlarzb_ updates the second-row second-column entry");
        ASSERT_EQ_DBL(c[4], -1855.0, 1.0e-9, "dlarzb_ updates the first-row trailing-column entry");
        ASSERT_EQ_DBL(c[5], -2254.0, 1.0e-9, "dlarzb_ updates the second-row trailing-column entry");
    }
}

static void test_dlarzb_quick_return_on_zero_columns(void) {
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
        double v[1] = {9.0};
        double t[1] = {8.0};
        double c[2] = {7.0, 6.0};
        double work[1] = {5.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(c[0], 7.0, 0.0, "dlarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_DBL(c[1], 6.0, 0.0, "dlarzb_ leaves c[1] unchanged on quick return");
        ASSERT_EQ_DBL(work[0], 5.0, 0.0, "dlarzb_ leaves work unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_dlarzb_applies_left_block_reflector();
    test_dlarzb_applies_right_block_reflector();
    test_dlarzb_quick_return_on_zero_columns();
    print_test_summary("dlarzb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
