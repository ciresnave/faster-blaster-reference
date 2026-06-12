/* Additional deterministic tests for stgsna_. */
#include "../test_common.h"

extern void stgsna_(char *job, char *howmny, int *select, int *n, const float *a, int *lda, const float *b, int *ldb,
                    const float *vl, int *ldvl, const float *vr, int *ldvr, float *s, float *dif, int *mm, int *m,
                    float *work, int *lwork, int *iwork, int *info);

static void test_stgsna_selected_subset_nonunit_layout(void) {
    TEST_SUITE("stgsna_ v2");
    TEST_CASE("Computes a selected subset in a non-unit stride layout");
    {
        char job = 'E';
        char howmny = 'S';
        int select[4] = {0, 1, 0, 1};
        int n = 4, lda = 5, ldb = 5, ldvl = 5, ldvr = 5, mm = 4, m = -1, lwork = 4, info = -1;
        float a[20] = {0.0F}, b[20] = {0.0F}, vl[20] = {0.0F}, vr[20] = {0.0F};
        float s[4] = {-3.0F, -4.0F, -5.0F, -6.0F}, dif[4] = {-7.0F, -8.0F, -9.0F, -10.0F}, work[4] = {0.0F};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = 1.0F;
        a[6] = 2.0F;
        a[12] = 3.0F;
        a[18] = 4.0F;
        b[0] = 5.0F;
        b[6] = 6.0F;
        b[12] = 7.0F;
        b[18] = 8.0F;
        vl[1] = 1.0F;
        vl[8] = 1.0F;
        vr[1] = 1.0F;
        vr[8] = 1.0F;

        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "stgsna_ accepts padded leading dimensions");
        ASSERT_EQ_INT(2, m, "stgsna_ counts the selected subset");
        ASSERT_EQ_FLT(6.3245554F, s[0], 1.0e-5F, "stgsna_ computes the first selected reciprocal estimate");
        ASSERT_EQ_FLT(8.9442719F, s[1], 1.0e-5F, "stgsna_ computes the second selected reciprocal estimate");
        ASSERT_EQ_FLT(-5.0F, s[2], 0.0F, "stgsna_ leaves trailing subset outputs untouched");
        ASSERT_EQ_FLT(-7.0F, dif[0], 0.0F, "stgsna_ leaves DIF untouched for JOB='E'");
        ASSERT_EQ_FLT(-8.0F, dif[1], 0.0F, "stgsna_ leaves DIF untouched for JOB='E'");
        ASSERT_EQ_FLT(-9.0F, dif[2], 0.0F, "stgsna_ leaves trailing dif outputs untouched");
    }
}

static void test_stgsna_rejects_mm_smaller_than_selected_count(void) {
    TEST_CASE("Rejects MM smaller than the selected eigenpair count");
    {
        char job = 'E';
        char howmny = 'S';
        int select[4] = {1, 0, 1, 1};
        int n = 4, lda = 6, ldb = 6, ldvl = 6, ldvr = 6, mm = 2, m = -1, lwork = 4, info = -1;
        float a[24] = {0.0F}, b[24] = {0.0F}, vl[24] = {0.0F}, vr[24] = {0.0F};
        float s[4] = {-1.0F, -2.0F, -3.0F, -4.0F}, dif[4] = {-5.0F, -6.0F, -7.0F, -8.0F}, work[4] = {0.0F};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = 1.0F;
        a[7] = 2.0F;
        a[14] = 3.0F;
        a[21] = 4.0F;
        b[0] = 5.0F;
        b[7] = 6.0F;
        b[14] = 7.0F;
        b[21] = 8.0F;

        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(-15, info, "stgsna_ rejects MM smaller than the selected eigenpair count");
        ASSERT_EQ_INT(3, m, "stgsna_ reports the full selected eigenpair count before rejecting MM");
    }
}

static void test_stgsna_all_eigenpairs_nonunit_layout(void) {
    TEST_CASE("Computes all eigenpairs in a non-unit stride layout");
    {
        char job = 'E';
        char howmny = 'A';
        int select[4] = {0, 0, 0, 0};
        int n = 4, lda = 5, ldb = 5, ldvl = 5, ldvr = 5, mm = 4, m = -1, lwork = 4, info = -1;
        float a[20] = {0.0F}, b[20] = {0.0F}, vl[20] = {0.0F}, vr[20] = {0.0F};
        float s[4] = {0.0F, 0.0F, 0.0F, 0.0F}, dif[4] = {0.0F, 0.0F, 0.0F, 0.0F}, work[4] = {0.0F};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = 1.0F;
        a[6] = 2.0F;
        a[12] = 3.0F;
        a[18] = 4.0F;
        b[0] = 5.0F;
        b[6] = 6.0F;
        b[12] = 7.0F;
        b[18] = 8.0F;
        vl[0] = 1.0F;
        vl[6] = 1.0F;
        vl[12] = 1.0F;
        vl[18] = 1.0F;
        vr[0] = 1.0F;
        vr[6] = 1.0F;
        vr[12] = 1.0F;
        vr[18] = 1.0F;

        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "stgsna_ accepts HOWMNY='A' with padded layouts");
        ASSERT_EQ_INT(4, m, "stgsna_ counts all eigenpairs with padded layouts");
        ASSERT_EQ_FLT(8.9442719F, s[3], 1.0e-5F, "stgsna_ sets the final reciprocal estimate");
        ASSERT_EQ_FLT(7.6157732F, s[2], 1.0e-5F, "stgsna_ sets an interior reciprocal estimate");
        ASSERT_EQ_FLT(0.0F, dif[2], 0.0F, "stgsna_ leaves DIF untouched for JOB='E'");
    }
}

static void test_stgsna_rejects_invalid_howmny(void) {
    TEST_CASE("Rejects invalid HOWMNY values");
    {
        char job = 'E';
        char howmny = 'B';
        int select[4] = {1, 0, 1, 0};
        int n = 4, lda = 4, ldb = 4, ldvl = 4, ldvr = 4, mm = 4, m = -1, lwork = 4, info = 0;
        float a[16] = {0.0F}, b[16] = {0.0F}, vl[16] = {0.0F}, vr[16] = {0.0F};
        float s[4] = {0.0F}, dif[4] = {0.0F}, work[4] = {0.0F};
        int iwork[4] = {0, 0, 0, 0};

        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(-2, info, "stgsna_ rejects invalid HOWMNY values");
    }
}

int main(void) {
    srand(42);
    test_stgsna_selected_subset_nonunit_layout();
    test_stgsna_rejects_mm_smaller_than_selected_count();
    test_stgsna_all_eigenpairs_nonunit_layout();
    test_stgsna_rejects_invalid_howmny();
    print_test_summary("stgsna_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
