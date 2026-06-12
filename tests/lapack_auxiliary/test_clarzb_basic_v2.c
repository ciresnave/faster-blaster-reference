/* Additional tests for clarzb_ */
#include "../test_common.h"

extern void clarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                    float _Complex *v, int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc,
                    float _Complex *work, int *ldwork);

static void test_clarzb_detects_unsupported_storage_form(void) {
    TEST_SUITE("clarzb_ v2");
    TEST_CASE("Detects unsupported direct/storev combination and leaves data unchanged");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 3;
        int n = 2;
        int k = 2;
        int l = 1;
        int ldv = 2;
        int ldt = 2;
        int ldc = 4;
        int ldwork = 2;
        float _Complex v[2] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F)};
        float _Complex t[4] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F), csetf(0.0F, 0.0F), csetf(3.0F, 2.0F)};
        float _Complex c[8] = {csetf(1.0F, 0.0F), csetf(2.0F, 1.0F),  csetf(3.0F, -2.0F), csetf(4.0F, 3.0F),
                               csetf(5.0F, 0.0F), csetf(6.0F, -1.0F), csetf(7.0F, 2.0F),  csetf(8.0F, -3.0F)};
        float _Complex work[4] = {csetf(9.0F, 1.0F), csetf(10.0F, 2.0F), csetf(11.0F, 3.0F), csetf(12.0F, 4.0F)};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(c[0] - csetf(1.0F, 0.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[0] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(2.0F, 1.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[1] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(c[2] - csetf(3.0F, -2.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[2] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(4.0F, 3.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[3] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(c[4] - csetf(5.0F, 0.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[4] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(c[5] - csetf(6.0F, -1.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[5] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(c[6] - csetf(7.0F, 2.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[6] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(c[7] - csetf(8.0F, -3.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[7] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(work[0] - csetf(9.0F, 1.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves work[0] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(work[1] - csetf(10.0F, 2.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves work[1] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(work[2] - csetf(11.0F, 3.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves work[2] unchanged for unsupported storage");
        ASSERT_EQ_FLT(cabsf(work[3] - csetf(12.0F, 4.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves work[3] unchanged for unsupported storage");
    }
}

static void test_clarzb_updates_only_active_row_subset(void) {
    TEST_CASE("Updates only the active row subset in a non-unit stride layout");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'B';
        char storev = 'R';
        int m = 4;
        int n = 2;
        int k = 2;
        int l = 1;
        int ldv = 2;
        int ldt = 2;
        int ldc = 5;
        int ldwork = 3;
        float _Complex v[2] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F)};
        float _Complex t[4] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F), csetf(0.0F, 0.0F), csetf(3.0F, 2.0F)};
        float _Complex c[10] = {csetf(1.0F, 0.0F),  csetf(2.0F, 1.0F),  csetf(99.0F, -99.0F), csetf(3.0F, -2.0F),
                                csetf(-7.0F, 8.0F), csetf(0.0F, 1.0F),  csetf(-1.0F, 2.0F),   csetf(199.0F, 199.0F),
                                csetf(4.0F, 1.0F),  csetf(9.0F, -10.0F)};
        float _Complex work[6] = {csetf(7.0F, 11.0F),  csetf(-13.0F, 17.0F), csetf(21.0F, -22.0F),
                                  csetf(31.0F, 32.0F), csetf(-41.0F, 42.0F), csetf(51.0F, -52.0F)};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(work[0] - csetf(-3.0F, -7.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first active work entry");
        ASSERT_EQ_FLT(cabsf(work[1] - csetf(3.0F, -7.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second active work entry");
        ASSERT_EQ_FLT(cabsf(work[2] - csetf(21.0F, -22.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded work slot unchanged");
        ASSERT_EQ_FLT(cabsf(work[3] - csetf(39.0F, -28.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the third active work entry");
        ASSERT_EQ_FLT(cabsf(work[4] - csetf(46.0F, 13.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the fourth active work entry");
        ASSERT_EQ_FLT(cabsf(work[5] - csetf(51.0F, -52.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the second padded work slot unchanged");
        ASSERT_EQ_FLT(cabsf(c[0] - csetf(4.0F, 7.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first active entry in column 0");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(-37.0F, 29.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second active entry in column 0");
        ASSERT_EQ_FLT(cabsf(c[2] - csetf(99.0F, -99.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the inactive subset row in column 0 unchanged");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(-51.0F, 103.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the trailing active row in column 0");
        ASSERT_EQ_FLT(cabsf(c[4] - csetf(-7.0F, 8.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_FLT(cabsf(c[5] - csetf(-3.0F, 8.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first active entry in column 1");
        ASSERT_EQ_FLT(cabsf(c[6] - csetf(-47.0F, -11.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second active entry in column 1");
        ASSERT_EQ_FLT(cabsf(c[7] - csetf(199.0F, 199.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the inactive subset row in column 1 unchanged");
        ASSERT_EQ_FLT(cabsf(c[8] - csetf(-111.0F, 25.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the trailing active row in column 1");
        ASSERT_EQ_FLT(cabsf(c[9] - csetf(9.0F, -10.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded row in column 1 unchanged");
    }
}

static void test_clarzb_detects_unsupported_storev_form(void) {
    TEST_CASE("Detects unsupported storev form and leaves data unchanged");
    {
        char side = 'R';
        char trans = 'C';
        char direct = 'B';
        char storev = 'C';
        int m = 2;
        int n = 3;
        int k = 2;
        int l = 1;
        int ldv = 2;
        int ldt = 2;
        int ldc = 3;
        int ldwork = 3;
        float _Complex v[2] = {csetf(1.0F, -1.0F), csetf(2.0F, 2.0F)};
        float _Complex t[4] = {csetf(1.0F, 2.0F), csetf(3.0F, -1.0F), csetf(0.0F, 0.0F), csetf(2.0F, -1.0F)};
        float _Complex c[9] = {csetf(1.0F, 1.0F),  csetf(2.0F, -1.0F), csetf(-1.0F, 0.0F),
                               csetf(3.0F, 0.0F),  csetf(-1.0F, 2.0F), csetf(-2.0F, 0.0F),
                               csetf(2.0F, -1.0F), csetf(4.0F, 1.0F),  csetf(-3.0F, 0.0F)};
        float _Complex work[6] = {csetf(9.0F, 1.0F),  csetf(10.0F, 2.0F), csetf(11.0F, 3.0F),
                                  csetf(12.0F, 4.0F), csetf(13.0F, 5.0F), csetf(14.0F, 6.0F)};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(c[0] - csetf(1.0F, 1.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[0] unchanged for unsupported storev");
        ASSERT_EQ_FLT(cabsf(c[4] - csetf(-1.0F, 2.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[4] unchanged for unsupported storev");
        ASSERT_EQ_FLT(cabsf(c[7] - csetf(4.0F, 1.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves c[7] unchanged for unsupported storev");
        ASSERT_EQ_FLT(cabsf(work[0] - csetf(9.0F, 1.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves work[0] unchanged for unsupported storev");
        ASSERT_EQ_FLT(cabsf(work[5] - csetf(14.0F, 6.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves work[5] unchanged for unsupported storev");
    }
}

static void test_clarzb_updates_only_active_column_subset(void) {
    TEST_CASE("Updates only the active column subset on the right side in a non-unit stride layout");
    {
        char side = 'R';
        char trans = 'C';
        char direct = 'B';
        char storev = 'R';
        int m = 2;
        int n = 4;
        int k = 2;
        int l = 1;
        int ldv = 2;
        int ldt = 2;
        int ldc = 3;
        int ldwork = 3;
        float _Complex v[2] = {csetf(1.0F, -1.0F), csetf(2.0F, 2.0F)};
        float _Complex t[4] = {csetf(1.0F, 2.0F), csetf(3.0F, -1.0F), csetf(0.0F, 0.0F), csetf(2.0F, -1.0F)};
        float _Complex c[12] = {csetf(1.0F, 1.0F),   csetf(2.0F, -1.0F), csetf(-7.0F, 8.0F),   csetf(3.0F, 0.0F),
                                csetf(-1.0F, 2.0F),  csetf(-8.0F, 9.0F), csetf(101.0F, 10.0F), csetf(202.0F, -11.0F),
                                csetf(-9.0F, 10.0F), csetf(2.0F, -1.0F), csetf(4.0F, 1.0F),    csetf(-10.0F, 11.0F)};
        float _Complex work[6] = {csetf(7.0F, 11.0F),  csetf(-13.0F, 17.0F), csetf(21.0F, -22.0F),
                                  csetf(31.0F, 32.0F), csetf(-41.0F, 42.0F), csetf(51.0F, -52.0F)};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(work[0] - csetf(6.0F, 2.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first right-side work entry");
        ASSERT_EQ_FLT(cabsf(work[1] - csetf(15.0F, 10.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second right-side work entry");
        ASSERT_EQ_FLT(cabsf(work[2] - csetf(21.0F, -22.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded right-side work slot unchanged");
        ASSERT_EQ_FLT(cabsf(work[3] - csetf(24.0F, -13.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the third right-side work entry");
        ASSERT_EQ_FLT(cabsf(work[4] - csetf(39.0F, 0.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the fourth right-side work entry");
        ASSERT_EQ_FLT(cabsf(work[5] - csetf(51.0F, -52.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the second padded right-side work slot unchanged");
        ASSERT_EQ_FLT(cabsf(c[0] - csetf(-5.0F, -1.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the first active column entry");
        ASSERT_EQ_FLT(cabsf(c[1] - csetf(-13.0F, -11.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the second active column entry");
        ASSERT_EQ_FLT(cabsf(c[2] - csetf(-7.0F, 8.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_FLT(cabsf(c[3] - csetf(-21.0F, 13.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the next active column entry");
        ASSERT_EQ_FLT(cabsf(c[4] - csetf(-40.0F, 2.0F)), 0.0F, 1.0e-5F,
                      "clarzb_ updates the next active column trailing entry");
        ASSERT_EQ_FLT(cabsf(c[5] - csetf(-8.0F, 9.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded row in column 1 unchanged");
        ASSERT_EQ_FLT(cabsf(c[6] - csetf(101.0F, 10.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the inactive subset column unchanged");
        ASSERT_EQ_FLT(cabsf(c[7] - csetf(202.0F, -11.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the inactive subset trailing entry unchanged");
        ASSERT_EQ_FLT(cabsf(c[8] - csetf(-9.0F, 10.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded row in the inactive column unchanged");
        ASSERT_EQ_FLT(cabsf(c[9] - csetf(-24.0F, 65.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the trailing active column entry");
        ASSERT_EQ_FLT(cabsf(c[10] - csetf(-79.0F, 54.0F)), 0.0F, 1.0e-4F,
                      "clarzb_ updates the trailing active column trailing entry");
        ASSERT_EQ_FLT(cabsf(c[11] - csetf(-10.0F, 11.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded row in the trailing column unchanged");
    }
}

static void test_clarzb_quick_return_preserves_padded_layout(void) {
    TEST_CASE("Quick return with zero rows preserves padded layout");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'B';
        char storev = 'R';
        int m = 0;
        int n = 2;
        int k = 2;
        int l = 1;
        int ldv = 2;
        int ldt = 2;
        int ldc = 5;
        int ldwork = 3;
        float _Complex v[2] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F)};
        float _Complex t[4] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F), csetf(0.0F, 0.0F), csetf(3.0F, 2.0F)};
        float _Complex c[10] = {csetf(1.0F, 0.0F), csetf(2.0F, 1.0F), csetf(3.0F, 2.0F), csetf(4.0F, 3.0F),
                                csetf(5.0F, 4.0F), csetf(6.0F, 5.0F), csetf(7.0F, 6.0F), csetf(8.0F, 7.0F),
                                csetf(9.0F, 8.0F), csetf(10.0F, 9.0F)};
        float _Complex work[6] = {csetf(11.0F, 1.0F), csetf(12.0F, 2.0F), csetf(13.0F, 3.0F),
                                  csetf(14.0F, 4.0F), csetf(15.0F, 5.0F), csetf(16.0F, 6.0F)};

        clarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(cabsf(c[0] - csetf(1.0F, 0.0F)), 0.0F, 0.0F, "clarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_FLT(cabsf(c[9] - csetf(10.0F, 9.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded tail unchanged on quick return");
        ASSERT_EQ_FLT(cabsf(work[0] - csetf(11.0F, 1.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves work[0] unchanged on quick return");
        ASSERT_EQ_FLT(cabsf(work[5] - csetf(16.0F, 6.0F)), 0.0F, 0.0F,
                      "clarzb_ leaves the padded work tail unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_clarzb_detects_unsupported_storage_form();
    test_clarzb_updates_only_active_row_subset();
    test_clarzb_detects_unsupported_storev_form();
    test_clarzb_updates_only_active_column_subset();
    test_clarzb_quick_return_preserves_padded_layout();
    print_test_summary("clarzb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}