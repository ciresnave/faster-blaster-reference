/* Additional tests for dlarzb_ */
#include "../test_common.h"

extern void dlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, double *v,
                    int *ldv, double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork);

static void test_dlarzb_detects_unsupported_storage_form(void) {
    TEST_SUITE("dlarzb_ v2");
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
        double v[2] = {2.0, 3.0};
        double t[4] = {1.0, 4.0, 0.0, 5.0};
        double c[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        double work[4] = {9.0, 10.0, 11.0, 12.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "dlarzb_ leaves c[0] unchanged for unsupported storage");
        ASSERT_EQ_DBL(c[1], 2.0, 0.0, "dlarzb_ leaves c[1] unchanged for unsupported storage");
        ASSERT_EQ_DBL(c[2], 3.0, 0.0, "dlarzb_ leaves c[2] unchanged for unsupported storage");
        ASSERT_EQ_DBL(c[3], 4.0, 0.0, "dlarzb_ leaves c[3] unchanged for unsupported storage");
        ASSERT_EQ_DBL(c[4], 5.0, 0.0, "dlarzb_ leaves c[4] unchanged for unsupported storage");
        ASSERT_EQ_DBL(c[5], 6.0, 0.0, "dlarzb_ leaves c[5] unchanged for unsupported storage");
        ASSERT_EQ_DBL(c[6], 7.0, 0.0, "dlarzb_ leaves c[6] unchanged for unsupported storage");
        ASSERT_EQ_DBL(c[7], 8.0, 0.0, "dlarzb_ leaves c[7] unchanged for unsupported storage");
        ASSERT_EQ_DBL(work[0], 9.0, 0.0, "dlarzb_ leaves work[0] unchanged for unsupported storage");
        ASSERT_EQ_DBL(work[1], 10.0, 0.0, "dlarzb_ leaves work[1] unchanged for unsupported storage");
        ASSERT_EQ_DBL(work[2], 11.0, 0.0, "dlarzb_ leaves work[2] unchanged for unsupported storage");
        ASSERT_EQ_DBL(work[3], 12.0, 0.0, "dlarzb_ leaves work[3] unchanged for unsupported storage");
    }
}

static void test_dlarzb_updates_only_active_row_subset(void) {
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
        double v[2] = {2.0, 3.0};
        double t[4] = {1.0, 4.0, 0.0, 5.0};
        double c[10] = {1.0, 2.0, 99.0, 3.0, -77.0, 4.0, 5.0, 199.0, 6.0, -88.0};
        double work[6] = {123.0, 456.0, 777.0, 1234.0, 2345.0, 888.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(work[0], 7.0, 1.0e-12, "dlarzb_ updates the first active work entry");
        ASSERT_EQ_DBL(work[1], 16.0, 1.0e-12, "dlarzb_ updates the second active work entry");
        ASSERT_EQ_DBL(work[2], 777.0, 0.0, "dlarzb_ leaves the padded work slot unchanged");
        ASSERT_EQ_DBL(work[3], 83.0, 1.0e-12, "dlarzb_ updates the third active work entry");
        ASSERT_EQ_DBL(work[4], 179.0, 1.0e-12, "dlarzb_ updates the fourth active work entry");
        ASSERT_EQ_DBL(work[5], 888.0, 0.0, "dlarzb_ leaves the second padded work slot unchanged");
        ASSERT_EQ_DBL(c[0], -6.0, 1.0e-12, "dlarzb_ updates the first active entry in column 0");
        ASSERT_EQ_DBL(c[1], -81.0, 1.0e-12, "dlarzb_ updates the second active entry in column 0");
        ASSERT_EQ_DBL(c[2], 99.0, 0.0, "dlarzb_ leaves the inactive subset row in column 0 unchanged");
        ASSERT_EQ_DBL(c[3], -260.0, 1.0e-12, "dlarzb_ updates the trailing active row in column 0");
        ASSERT_EQ_DBL(c[4], -77.0, 0.0, "dlarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_DBL(c[5], -12.0, 1.0e-12, "dlarzb_ updates the first active entry in column 1");
        ASSERT_EQ_DBL(c[6], -174.0, 1.0e-12, "dlarzb_ updates the second active entry in column 1");
        ASSERT_EQ_DBL(c[7], 199.0, 0.0, "dlarzb_ leaves the inactive subset row in column 1 unchanged");
        ASSERT_EQ_DBL(c[8], -563.0, 1.0e-12, "dlarzb_ updates the trailing active row in column 1");
        ASSERT_EQ_DBL(c[9], -88.0, 0.0, "dlarzb_ leaves the padded row in column 1 unchanged");
    }
}

static void test_dlarzb_detects_unsupported_storev_form(void) {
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
        double v[2] = {7.0, 8.0};
        double t[4] = {1.0, 2.0, 0.0, 3.0};
        double c[9] = {1.0, 2.0, -1.0, 3.0, 4.0, -2.0, 5.0, 6.0, -3.0};
        double work[6] = {9.0, 10.0, 11.0, 12.0, 13.0, 14.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "dlarzb_ leaves c[0] unchanged for unsupported storev");
        ASSERT_EQ_DBL(c[4], 4.0, 0.0, "dlarzb_ leaves c[4] unchanged for unsupported storev");
        ASSERT_EQ_DBL(c[7], 6.0, 0.0, "dlarzb_ leaves c[7] unchanged for unsupported storev");
        ASSERT_EQ_DBL(work[0], 9.0, 0.0, "dlarzb_ leaves work[0] unchanged for unsupported storev");
        ASSERT_EQ_DBL(work[5], 14.0, 0.0, "dlarzb_ leaves work[5] unchanged for unsupported storev");
    }
}

static void test_dlarzb_updates_only_active_column_subset(void) {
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
        double v[2] = {7.0, 8.0};
        double t[4] = {1.0, 2.0, 0.0, 3.0};
        double c[12] = {1.0, 2.0, -77.0, 3.0, 4.0, -88.0, 101.0, 202.0, -99.0, 5.0, 6.0, -111.0};
        double work[6] = {11.0, 22.0, 333.0, 44.0, 55.0, 444.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(work[0], 36.0, 1.0e-12, "dlarzb_ updates the first right-side work entry");
        ASSERT_EQ_DBL(work[1], 44.0, 1.0e-12, "dlarzb_ updates the second right-side work entry");
        ASSERT_EQ_DBL(work[2], 333.0, 0.0, "dlarzb_ leaves the padded right-side work slot unchanged");
        ASSERT_EQ_DBL(work[3], 201.0, 1.0e-12, "dlarzb_ updates the third right-side work entry");
        ASSERT_EQ_DBL(work[4], 244.0, 1.0e-12, "dlarzb_ updates the fourth right-side work entry");
        ASSERT_EQ_DBL(work[5], 444.0, 0.0, "dlarzb_ leaves the second padded right-side work slot unchanged");
        ASSERT_EQ_DBL(c[0], -35.0, 1.0e-12, "dlarzb_ updates the first active column entry");
        ASSERT_EQ_DBL(c[1], -42.0, 1.0e-12, "dlarzb_ updates the second active column entry");
        ASSERT_EQ_DBL(c[2], -77.0, 0.0, "dlarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_DBL(c[3], -198.0, 1.0e-12, "dlarzb_ updates the next active column entry");
        ASSERT_EQ_DBL(c[4], -240.0, 1.0e-12, "dlarzb_ updates the next active column trailing entry");
        ASSERT_EQ_DBL(c[5], -88.0, 0.0, "dlarzb_ leaves the padded row in column 1 unchanged");
        ASSERT_EQ_DBL(c[6], 101.0, 0.0, "dlarzb_ leaves the inactive subset column unchanged");
        ASSERT_EQ_DBL(c[7], 202.0, 0.0, "dlarzb_ leaves the inactive subset column trailing entry unchanged");
        ASSERT_EQ_DBL(c[8], -99.0, 0.0, "dlarzb_ leaves the padded row in the inactive column unchanged");
        ASSERT_EQ_DBL(c[9], -1855.0, 1.0e-10, "dlarzb_ updates the trailing active column entry");
        ASSERT_EQ_DBL(c[10], -2254.0, 1.0e-9, "dlarzb_ updates the trailing active column trailing entry");
        ASSERT_EQ_DBL(c[11], -111.0, 0.0, "dlarzb_ leaves the padded row in the trailing column unchanged");
    }
}

static void test_dlarzb_quick_return_preserves_padded_layout(void) {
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
        double v[2] = {2.0, 3.0};
        double t[4] = {1.0, 4.0, 0.0, 5.0};
        double c[10] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0};
        double work[6] = {11.0, 12.0, 13.0, 14.0, 15.0, 16.0};

        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "dlarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_DBL(c[9], 10.0, 0.0, "dlarzb_ leaves the padded tail unchanged on quick return");
        ASSERT_EQ_DBL(work[0], 11.0, 0.0, "dlarzb_ leaves work[0] unchanged on quick return");
        ASSERT_EQ_DBL(work[5], 16.0, 0.0, "dlarzb_ leaves the padded work tail unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_dlarzb_detects_unsupported_storage_form();
    test_dlarzb_updates_only_active_row_subset();
    test_dlarzb_detects_unsupported_storev_form();
    test_dlarzb_updates_only_active_column_subset();
    test_dlarzb_quick_return_preserves_padded_layout();
    print_test_summary("dlarzb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}