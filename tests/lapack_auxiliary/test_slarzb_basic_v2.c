/* Additional tests for slarzb_ */
#include "../test_common.h"

extern void slarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, float *v,
                    int *ldv, float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);

static void test_slarzb_detects_unsupported_storage_form(void) {
    TEST_SUITE("slarzb_ v2");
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
        float v[2] = {2.0F, 3.0F};
        float t[4] = {1.0F, 4.0F, 0.0F, 5.0F};
        float c[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
        float work[4] = {9.0F, 10.0F, 11.0F, 12.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(c[0], 1.0F, 0.0F, "slarzb_ leaves c[0] unchanged for unsupported storage");
        ASSERT_EQ_FLT(c[1], 2.0F, 0.0F, "slarzb_ leaves c[1] unchanged for unsupported storage");
        ASSERT_EQ_FLT(c[2], 3.0F, 0.0F, "slarzb_ leaves c[2] unchanged for unsupported storage");
        ASSERT_EQ_FLT(c[3], 4.0F, 0.0F, "slarzb_ leaves c[3] unchanged for unsupported storage");
        ASSERT_EQ_FLT(c[4], 5.0F, 0.0F, "slarzb_ leaves c[4] unchanged for unsupported storage");
        ASSERT_EQ_FLT(c[5], 6.0F, 0.0F, "slarzb_ leaves c[5] unchanged for unsupported storage");
        ASSERT_EQ_FLT(c[6], 7.0F, 0.0F, "slarzb_ leaves c[6] unchanged for unsupported storage");
        ASSERT_EQ_FLT(c[7], 8.0F, 0.0F, "slarzb_ leaves c[7] unchanged for unsupported storage");
        ASSERT_EQ_FLT(work[0], 9.0F, 0.0F, "slarzb_ leaves work[0] unchanged for unsupported storage");
        ASSERT_EQ_FLT(work[1], 10.0F, 0.0F, "slarzb_ leaves work[1] unchanged for unsupported storage");
        ASSERT_EQ_FLT(work[2], 11.0F, 0.0F, "slarzb_ leaves work[2] unchanged for unsupported storage");
        ASSERT_EQ_FLT(work[3], 12.0F, 0.0F, "slarzb_ leaves work[3] unchanged for unsupported storage");
    }
}

static void test_slarzb_updates_only_active_row_subset(void) {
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
        float v[2] = {2.0F, 3.0F};
        float t[4] = {1.0F, 4.0F, 0.0F, 5.0F};
        float c[10] = {1.0F, 2.0F, 99.0F, 3.0F, -77.0F, 4.0F, 5.0F, 199.0F, 6.0F, -88.0F};
        float work[6] = {123.0F, 456.0F, 777.0F, 1234.0F, 2345.0F, 888.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(work[0], 7.0F, 1.0e-6F, "slarzb_ updates the first active work entry");
        ASSERT_EQ_FLT(work[1], 16.0F, 1.0e-6F, "slarzb_ updates the second active work entry");
        ASSERT_EQ_FLT(work[2], 777.0F, 0.0F, "slarzb_ leaves the padded work slot unchanged");
        ASSERT_EQ_FLT(work[3], 83.0F, 1.0e-6F, "slarzb_ updates the third active work entry");
        ASSERT_EQ_FLT(work[4], 179.0F, 1.0e-6F, "slarzb_ updates the fourth active work entry");
        ASSERT_EQ_FLT(work[5], 888.0F, 0.0F, "slarzb_ leaves the second padded work slot unchanged");
        ASSERT_EQ_FLT(c[0], -6.0F, 1.0e-6F, "slarzb_ updates the first active entry in column 0");
        ASSERT_EQ_FLT(c[1], -81.0F, 1.0e-6F, "slarzb_ updates the second active entry in column 0");
        ASSERT_EQ_FLT(c[2], 99.0F, 0.0F, "slarzb_ leaves the inactive subset row in column 0 unchanged");
        ASSERT_EQ_FLT(c[3], -260.0F, 1.0e-5F, "slarzb_ updates the trailing active row in column 0");
        ASSERT_EQ_FLT(c[4], -77.0F, 0.0F, "slarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_FLT(c[5], -12.0F, 1.0e-6F, "slarzb_ updates the first active entry in column 1");
        ASSERT_EQ_FLT(c[6], -174.0F, 1.0e-5F, "slarzb_ updates the second active entry in column 1");
        ASSERT_EQ_FLT(c[7], 199.0F, 0.0F, "slarzb_ leaves the inactive subset row in column 1 unchanged");
        ASSERT_EQ_FLT(c[8], -563.0F, 1.0e-4F, "slarzb_ updates the trailing active row in column 1");
        ASSERT_EQ_FLT(c[9], -88.0F, 0.0F, "slarzb_ leaves the padded row in column 1 unchanged");
    }
}

static void test_slarzb_detects_unsupported_storev_form(void) {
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
        float v[2] = {7.0F, 8.0F};
        float t[4] = {1.0F, 2.0F, 0.0F, 3.0F};
        float c[9] = {1.0F, 2.0F, -1.0F, 3.0F, 4.0F, -2.0F, 5.0F, 6.0F, -3.0F};
        float work[6] = {9.0F, 10.0F, 11.0F, 12.0F, 13.0F, 14.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(c[0], 1.0F, 0.0F, "slarzb_ leaves c[0] unchanged for unsupported storev");
        ASSERT_EQ_FLT(c[4], 4.0F, 0.0F, "slarzb_ leaves c[4] unchanged for unsupported storev");
        ASSERT_EQ_FLT(c[7], 6.0F, 0.0F, "slarzb_ leaves c[7] unchanged for unsupported storev");
        ASSERT_EQ_FLT(work[0], 9.0F, 0.0F, "slarzb_ leaves work[0] unchanged for unsupported storev");
        ASSERT_EQ_FLT(work[5], 14.0F, 0.0F, "slarzb_ leaves work[5] unchanged for unsupported storev");
    }
}

static void test_slarzb_updates_only_active_column_subset(void) {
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
        float v[2] = {7.0F, 8.0F};
        float t[4] = {1.0F, 2.0F, 0.0F, 3.0F};
        float c[12] = {1.0F, 2.0F, -77.0F, 3.0F, 4.0F, -88.0F, 101.0F, 202.0F, -99.0F, 5.0F, 6.0F, -111.0F};
        float work[6] = {11.0F, 22.0F, 333.0F, 44.0F, 55.0F, 444.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(work[0], 36.0F, 1.0e-6F, "slarzb_ updates the first right-side work entry");
        ASSERT_EQ_FLT(work[1], 44.0F, 1.0e-6F, "slarzb_ updates the second right-side work entry");
        ASSERT_EQ_FLT(work[2], 333.0F, 0.0F, "slarzb_ leaves the padded right-side work slot unchanged");
        ASSERT_EQ_FLT(work[3], 201.0F, 1.0e-6F, "slarzb_ updates the third right-side work entry");
        ASSERT_EQ_FLT(work[4], 244.0F, 1.0e-6F, "slarzb_ updates the fourth right-side work entry");
        ASSERT_EQ_FLT(work[5], 444.0F, 0.0F, "slarzb_ leaves the second padded right-side work slot unchanged");
        ASSERT_EQ_FLT(c[0], -35.0F, 1.0e-6F, "slarzb_ updates the first active column entry");
        ASSERT_EQ_FLT(c[1], -42.0F, 1.0e-6F, "slarzb_ updates the second active column entry");
        ASSERT_EQ_FLT(c[2], -77.0F, 0.0F, "slarzb_ leaves the padded row in column 0 unchanged");
        ASSERT_EQ_FLT(c[3], -198.0F, 1.0e-5F, "slarzb_ updates the next active column entry");
        ASSERT_EQ_FLT(c[4], -240.0F, 1.0e-5F, "slarzb_ updates the next active column trailing entry");
        ASSERT_EQ_FLT(c[5], -88.0F, 0.0F, "slarzb_ leaves the padded row in column 1 unchanged");
        ASSERT_EQ_FLT(c[6], 101.0F, 0.0F, "slarzb_ leaves the inactive subset column unchanged");
        ASSERT_EQ_FLT(c[7], 202.0F, 0.0F, "slarzb_ leaves the inactive subset column trailing entry unchanged");
        ASSERT_EQ_FLT(c[8], -99.0F, 0.0F, "slarzb_ leaves the padded row in the inactive column unchanged");
        ASSERT_EQ_FLT(c[9], -1855.0F, 1.0e-4F, "slarzb_ updates the trailing active column entry");
        ASSERT_EQ_FLT(c[10], -2254.0F, 1.0e-3F, "slarzb_ updates the trailing active column trailing entry");
        ASSERT_EQ_FLT(c[11], -111.0F, 0.0F, "slarzb_ leaves the padded row in the trailing column unchanged");
    }
}

static void test_slarzb_quick_return_preserves_padded_layout(void) {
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
        float v[2] = {2.0F, 3.0F};
        float t[4] = {1.0F, 4.0F, 0.0F, 5.0F};
        float c[10] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F, 10.0F};
        float work[6] = {11.0F, 12.0F, 13.0F, 14.0F, 15.0F, 16.0F};

        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(c[0], 1.0F, 0.0F, "slarzb_ leaves c[0] unchanged on quick return");
        ASSERT_EQ_FLT(c[9], 10.0F, 0.0F, "slarzb_ leaves the padded tail unchanged on quick return");
        ASSERT_EQ_FLT(work[0], 11.0F, 0.0F, "slarzb_ leaves work[0] unchanged on quick return");
        ASSERT_EQ_FLT(work[5], 16.0F, 0.0F, "slarzb_ leaves the padded work tail unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_slarzb_detects_unsupported_storage_form();
    test_slarzb_updates_only_active_row_subset();
    test_slarzb_detects_unsupported_storev_form();
    test_slarzb_updates_only_active_column_subset();
    test_slarzb_quick_return_preserves_padded_layout();
    print_test_summary("slarzb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}