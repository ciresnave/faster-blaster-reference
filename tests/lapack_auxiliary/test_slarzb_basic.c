/* Tests for slarzb_ */
#include "../test_common.h"

extern void slarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, float *v,
                    int *ldv, float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);

static void test_slarzb_applies_left_block_reflector(void) {
    TEST_SUITE("slarzb_ basic");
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
        float v[2] = {2.0F, 3.0F};
        float t[4] = {1.0F, 4.0F, 0.0F, 5.0F};
        float c[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(work[0], 7.0F, 1.0e-6F, "slarzb_ computes the first left work entry");
        ASSERT_EQ_FLT(work[1], 16.0F, 1.0e-6F, "slarzb_ computes the second left work entry");
        ASSERT_EQ_FLT(work[2], 83.0F, 1.0e-6F, "slarzb_ computes the third left work entry");
        ASSERT_EQ_FLT(work[3], 179.0F, 1.0e-6F, "slarzb_ computes the fourth left work entry");
        ASSERT_EQ_FLT(c[0], -6.0F, 1.0e-6F, "slarzb_ updates the first-column first-row entry");
        ASSERT_EQ_FLT(c[1], -81.0F, 1.0e-6F, "slarzb_ updates the first-column second-row entry");
        ASSERT_EQ_FLT(c[2], -260.0F, 1.0e-6F, "slarzb_ updates the first-column trailing-row entry");
        ASSERT_EQ_FLT(c[3], -12.0F, 1.0e-6F, "slarzb_ updates the second-column first-row entry");
        ASSERT_EQ_FLT(c[4], -174.0F, 1.0e-6F, "slarzb_ updates the second-column second-row entry");
        ASSERT_EQ_FLT(c[5], -563.0F, 1.0e-6F, "slarzb_ updates the second-column trailing-row entry");
    }
}

static void test_slarzb_applies_right_block_reflector(void) {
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
        float v[2] = {7.0F, 8.0F};
        float t[4] = {1.0F, 2.0F, 0.0F, 3.0F};
        float c[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(work[0], 36.0F, 1.0e-6F, "slarzb_ computes the first right work entry");
        ASSERT_EQ_FLT(work[1], 44.0F, 1.0e-6F, "slarzb_ computes the second right work entry");
        ASSERT_EQ_FLT(work[2], 201.0F, 1.0e-6F, "slarzb_ computes the third right work entry");
        ASSERT_EQ_FLT(work[3], 244.0F, 1.0e-6F, "slarzb_ computes the fourth right work entry");
        ASSERT_EQ_FLT(c[0], -35.0F, 1.0e-6F, "slarzb_ updates the first-row first-column entry");
        ASSERT_EQ_FLT(c[1], -42.0F, 1.0e-6F, "slarzb_ updates the second-row first-column entry");
        ASSERT_EQ_FLT(c[2], -198.0F, 1.0e-6F, "slarzb_ updates the first-row second-column entry");
        ASSERT_EQ_FLT(c[3], -240.0F, 1.0e-6F, "slarzb_ updates the second-row second-column entry");
        ASSERT_EQ_FLT(c[4], -1855.0F, 1.0e-4F, "slarzb_ updates the first-row trailing-column entry");
        ASSERT_EQ_FLT(c[5], -2254.0F, 1.0e-4F, "slarzb_ updates the second-row trailing-column entry");
    }
}

static void test_slarzb_quick_return_on_zero_columns(void) {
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
        float v[1] = {9.0F};
        float t[1] = {8.0F};
        float c[2] = {7.0F, 6.0F};
        float work[1] = {5.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(c[0], 7.0F, 0.0F, "slarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_FLT(c[1], 6.0F, 0.0F, "slarzb_ leaves c[1] unchanged on quick return");
        ASSERT_EQ_FLT(work[0], 5.0F, 0.0F, "slarzb_ leaves work unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_slarzb_applies_left_block_reflector();
    test_slarzb_applies_right_block_reflector();
    test_slarzb_quick_return_on_zero_columns();
    print_test_summary("slarzb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
