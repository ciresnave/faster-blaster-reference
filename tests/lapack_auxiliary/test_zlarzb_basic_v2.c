/* Additional tests for zlarzb_ */
#include "../test_common.h"

extern void zlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                    double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc,
                    double _Complex *work, int *ldwork);

static void test_zlarzb_detects_unsupported_storage_form(void) {
    TEST_SUITE("zlarzb_ v2");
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
        double _Complex v[2] = {cset(1.0, 1.0), cset(2.0, -1.0)};
        double _Complex t[4] = {cset(1.0, 1.0), cset(2.0, -1.0), cset(0.0, 0.0), cset(3.0, 2.0)};
        double _Complex c[8] = {cset(1.0, 0.0), cset(2.0, 1.0),  cset(3.0, -2.0), cset(4.0, 3.0),
                                cset(5.0, 0.0), cset(6.0, -1.0), cset(7.0, 2.0),  cset(8.0, -3.0)};
        double _Complex work[4] = {cset(9.0, 1.0), cset(10.0, 2.0), cset(11.0, 3.0), cset(12.0, 4.0)};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(c[0] - cset(1.0, 0.0)), 0.0, 0.0, "zlarzb_ leaves c[0] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(c[1] - cset(2.0, 1.0)), 0.0, 0.0, "zlarzb_ leaves c[1] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(c[2] - cset(3.0, -2.0)), 0.0, 0.0, "zlarzb_ leaves c[2] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(c[3] - cset(4.0, 3.0)), 0.0, 0.0, "zlarzb_ leaves c[3] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(c[4] - cset(5.0, 0.0)), 0.0, 0.0, "zlarzb_ leaves c[4] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(c[5] - cset(6.0, -1.0)), 0.0, 0.0, "zlarzb_ leaves c[5] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(c[6] - cset(7.0, 2.0)), 0.0, 0.0, "zlarzb_ leaves c[6] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(c[7] - cset(8.0, -3.0)), 0.0, 0.0, "zlarzb_ leaves c[7] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(work[0] - cset(9.0, 1.0)), 0.0, 0.0,
                      "zlarzb_ leaves work[0] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(work[1] - cset(10.0, 2.0)), 0.0, 0.0,
                      "zlarzb_ leaves work[1] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(work[2] - cset(11.0, 3.0)), 0.0, 0.0,
                      "zlarzb_ leaves work[2] unchanged for unsupported storage");
        ASSERT_EQ_DBL(cabs(work[3] - cset(12.0, 4.0)), 0.0, 0.0,
                      "zlarzb_ leaves work[3] unchanged for unsupported storage");
    }
}

static void test_zlarzb_updates_only_active_row_subset(void) {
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
        double _Complex v[2] = {cset(1.0, 1.0), cset(2.0, -1.0)};
        double _Complex t[4] = {cset(1.0, 1.0), cset(2.0, -1.0), cset(0.0, 0.0), cset(3.0, 2.0)};
        double _Complex c[10] = {cset(1.0, 0.0),  cset(2.0, 1.0),  cset(99.0, -99.0), cset(3.0, -2.0),
                                 cset(-7.0, 8.0), cset(0.0, 1.0),  cset(-1.0, 2.0),   cset(199.0, 199.0),
                                 cset(4.0, 1.0),  cset(9.0, -10.0)};
        double _Complex work[6] = {cset(7.0, 11.0),  cset(-13.0, 17.0), cset(21.0, -22.0),
                                   cset(31.0, 32.0), cset(-41.0, 42.0), cset(51.0, -52.0)};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(work[0] - cset(-3.0, -7.0)), 0.0, 1.0e-12, "zlarzb_ updates the first active work entry");
        ASSERT_EQ_DBL(cabs(work[1] - cset(3.0, -7.0)), 0.0, 1.0e-12, "zlarzb_ updates the second active work entry");
        ASSERT_EQ_DBL(cabs(work[2] - cset(21.0, -22.0)), 0.0, 0.0, "zlarzb_ leaves the padded work slot unchanged");
        ASSERT_EQ_DBL(cabs(work[3] - cset(39.0, -28.0)), 0.0, 1.0e-12, "zlarzb_ updates the third active work entry");
        ASSERT_EQ_DBL(cabs(work[4] - cset(46.0, 13.0)), 0.0, 1.0e-12, "zlarzb_ updates the fourth active work entry");
        ASSERT_EQ_DBL(cabs(work[5] - cset(51.0, -52.0)), 0.0, 0.0,
                      "zlarzb_ leaves the second padded work slot unchanged");
        ASSERT_EQ_DBL(cabs(c[0] - cset(4.0, 7.0)), 0.0, 1.0e-12, "zlarzb_ updates the first active entry in column 0");
        ASSERT_EQ_DBL(cabs(c[1] - cset(-37.0, 29.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the second active entry in column 0");
        ASSERT_EQ_DBL(cabs(c[2] - cset(99.0, -99.0)), 0.0, 0.0,
                      "zlarzb_ leaves the inactive subset row in column 0 unchanged");
        ASSERT_EQ_DBL(cabs(c[3] - cset(-51.0, 103.0)), 0.0, 1.0e-11,
                      "zlarzb_ updates the trailing active row in column 0");
        ASSERT_EQ_DBL(cabs(c[4] - cset(-7.0, 8.0)), 0.0, 0.0, "zlarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_DBL(cabs(c[5] - cset(-3.0, 8.0)), 0.0, 1.0e-12, "zlarzb_ updates the first active entry in column 1");
        ASSERT_EQ_DBL(cabs(c[6] - cset(-47.0, -11.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the second active entry in column 1");
        ASSERT_EQ_DBL(cabs(c[7] - cset(199.0, 199.0)), 0.0, 0.0,
                      "zlarzb_ leaves the inactive subset row in column 1 unchanged");
        ASSERT_EQ_DBL(cabs(c[8] - cset(-111.0, 25.0)), 0.0, 1.0e-11,
                      "zlarzb_ updates the trailing active row in column 1");
        ASSERT_EQ_DBL(cabs(c[9] - cset(9.0, -10.0)), 0.0, 0.0, "zlarzb_ leaves the padded row in column 1 unchanged");
    }
}

static void test_zlarzb_detects_unsupported_storev_form(void) {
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
        double _Complex v[2] = {cset(1.0, -1.0), cset(2.0, 2.0)};
        double _Complex t[4] = {cset(1.0, 2.0), cset(3.0, -1.0), cset(0.0, 0.0), cset(2.0, -1.0)};
        double _Complex c[9] = {cset(1.0, 1.0),  cset(2.0, -1.0), cset(-1.0, 0.0), cset(3.0, 0.0), cset(-1.0, 2.0),
                                cset(-2.0, 0.0), cset(2.0, -1.0), cset(4.0, 1.0),  cset(-3.0, 0.0)};
        double _Complex work[6] = {cset(9.0, 1.0),  cset(10.0, 2.0), cset(11.0, 3.0),
                                   cset(12.0, 4.0), cset(13.0, 5.0), cset(14.0, 6.0)};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(c[0] - cset(1.0, 1.0)), 0.0, 0.0, "zlarzb_ leaves c[0] unchanged for unsupported storev");
        ASSERT_EQ_DBL(cabs(c[4] - cset(-1.0, 2.0)), 0.0, 0.0, "zlarzb_ leaves c[4] unchanged for unsupported storev");
        ASSERT_EQ_DBL(cabs(c[7] - cset(4.0, 1.0)), 0.0, 0.0, "zlarzb_ leaves c[7] unchanged for unsupported storev");
        ASSERT_EQ_DBL(cabs(work[0] - cset(9.0, 1.0)), 0.0, 0.0,
                      "zlarzb_ leaves work[0] unchanged for unsupported storev");
        ASSERT_EQ_DBL(cabs(work[5] - cset(14.0, 6.0)), 0.0, 0.0,
                      "zlarzb_ leaves work[5] unchanged for unsupported storev");
    }
}

static void test_zlarzb_updates_only_active_column_subset(void) {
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
        double _Complex v[2] = {cset(1.0, -1.0), cset(2.0, 2.0)};
        double _Complex t[4] = {cset(1.0, 2.0), cset(3.0, -1.0), cset(0.0, 0.0), cset(2.0, -1.0)};
        double _Complex c[12] = {cset(1.0, 1.0),   cset(2.0, -1.0), cset(-7.0, 8.0),   cset(3.0, 0.0),
                                 cset(-1.0, 2.0),  cset(-8.0, 9.0), cset(101.0, 10.0), cset(202.0, -11.0),
                                 cset(-9.0, 10.0), cset(2.0, -1.0), cset(4.0, 1.0),    cset(-10.0, 11.0)};
        double _Complex work[6] = {cset(7.0, 11.0),  cset(-13.0, 17.0), cset(21.0, -22.0),
                                   cset(31.0, 32.0), cset(-41.0, 42.0), cset(51.0, -52.0)};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(work[0] - cset(6.0, 2.0)), 0.0, 1.0e-12, "zlarzb_ updates the first right-side work entry");
        ASSERT_EQ_DBL(cabs(work[1] - cset(15.0, 10.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the second right-side work entry");
        ASSERT_EQ_DBL(cabs(work[2] - cset(21.0, -22.0)), 0.0, 0.0,
                      "zlarzb_ leaves the padded right-side work slot unchanged");
        ASSERT_EQ_DBL(cabs(work[3] - cset(24.0, -13.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the third right-side work entry");
        ASSERT_EQ_DBL(cabs(work[4] - cset(39.0, 0.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the fourth right-side work entry");
        ASSERT_EQ_DBL(cabs(work[5] - cset(51.0, -52.0)), 0.0, 0.0,
                      "zlarzb_ leaves the second padded right-side work slot unchanged");
        ASSERT_EQ_DBL(cabs(c[0] - cset(-5.0, -1.0)), 0.0, 1.0e-12, "zlarzb_ updates the first active column entry");
        ASSERT_EQ_DBL(cabs(c[1] - cset(-13.0, -11.0)), 0.0, 1.0e-12, "zlarzb_ updates the second active column entry");
        ASSERT_EQ_DBL(cabs(c[2] - cset(-7.0, 8.0)), 0.0, 0.0, "zlarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_DBL(cabs(c[3] - cset(-21.0, 13.0)), 0.0, 1.0e-12, "zlarzb_ updates the next active column entry");
        ASSERT_EQ_DBL(cabs(c[4] - cset(-40.0, 2.0)), 0.0, 1.0e-12,
                      "zlarzb_ updates the next active column trailing entry");
        ASSERT_EQ_DBL(cabs(c[5] - cset(-8.0, 9.0)), 0.0, 0.0, "zlarzb_ leaves the padded row in column 1 unchanged");
        ASSERT_EQ_DBL(cabs(c[6] - cset(101.0, 10.0)), 0.0, 0.0, "zlarzb_ leaves the inactive subset column unchanged");
        ASSERT_EQ_DBL(cabs(c[7] - cset(202.0, -11.0)), 0.0, 0.0,
                      "zlarzb_ leaves the inactive subset trailing entry unchanged");
        ASSERT_EQ_DBL(cabs(c[8] - cset(-9.0, 10.0)), 0.0, 0.0,
                      "zlarzb_ leaves the padded row in the inactive column unchanged");
        ASSERT_EQ_DBL(cabs(c[9] - cset(-24.0, 65.0)), 0.0, 1.0e-11, "zlarzb_ updates the trailing active column entry");
        ASSERT_EQ_DBL(cabs(c[10] - cset(-79.0, 54.0)), 0.0, 1.0e-11,
                      "zlarzb_ updates the trailing active column trailing entry");
        ASSERT_EQ_DBL(cabs(c[11] - cset(-10.0, 11.0)), 0.0, 0.0,
                      "zlarzb_ leaves the padded row in the trailing column unchanged");
    }
}

static void test_zlarzb_quick_return_preserves_padded_layout(void) {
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
        double _Complex v[2] = {cset(1.0, 1.0), cset(2.0, -1.0)};
        double _Complex t[4] = {cset(1.0, 1.0), cset(2.0, -1.0), cset(0.0, 0.0), cset(3.0, 2.0)};
        double _Complex c[10] = {cset(1.0, 0.0), cset(2.0, 1.0), cset(3.0, 2.0), cset(4.0, 3.0), cset(5.0, 4.0),
                                 cset(6.0, 5.0), cset(7.0, 6.0), cset(8.0, 7.0), cset(9.0, 8.0), cset(10.0, 9.0)};
        double _Complex work[6] = {cset(11.0, 1.0), cset(12.0, 2.0), cset(13.0, 3.0),
                                   cset(14.0, 4.0), cset(15.0, 5.0), cset(16.0, 6.0)};

        zlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(cabs(c[0] - cset(1.0, 0.0)), 0.0, 0.0, "zlarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_DBL(cabs(c[9] - cset(10.0, 9.0)), 0.0, 0.0,
                      "zlarzb_ leaves the padded tail unchanged on quick return");
        ASSERT_EQ_DBL(cabs(work[0] - cset(11.0, 1.0)), 0.0, 0.0, "zlarzb_ leaves work[0] unchanged on quick return");
        ASSERT_EQ_DBL(cabs(work[5] - cset(16.0, 6.0)), 0.0, 0.0,
                      "zlarzb_ leaves the padded work tail unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_zlarzb_detects_unsupported_storage_form();
    test_zlarzb_updates_only_active_row_subset();
    test_zlarzb_detects_unsupported_storev_form();
    test_zlarzb_updates_only_active_column_subset();
    test_zlarzb_quick_return_preserves_padded_layout();
    print_test_summary("zlarzb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}