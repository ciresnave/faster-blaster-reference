/* Additional deterministic tests for dtgsna_. */
#include "../test_common.h"

extern void dtgsna_(char *job, char *howmny, int *select, int *n, const double *a, int *lda, const double *b, int *ldb,
                    const double *vl, int *ldvl, const double *vr, int *ldvr, double *s, double *dif, int *mm, int *m,
                    double *work, int *lwork, int *iwork, int *info);

static void test_dtgsna_selected_subset_nonunit_layout(void) {
    TEST_SUITE("dtgsna_ v2");
    TEST_CASE("Computes a selected subset in a non-unit stride layout");
    {
        char job = 'E';
        char howmny = 'S';
        int select[4] = {0, 1, 0, 1};
        int n = 4, lda = 5, ldb = 5, ldvl = 5, ldvr = 5, mm = 4, m = -1, lwork = 4, info = -1;
        double a[20] = {0.0}, b[20] = {0.0}, vl[20] = {0.0}, vr[20] = {0.0};
        double s[4] = {-3.0, -4.0, -5.0, -6.0}, dif[4] = {-7.0, -8.0, -9.0, -10.0}, work[4] = {0.0};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = 1.0;
        a[6] = 2.0;
        a[12] = 3.0;
        a[18] = 4.0;
        b[0] = 5.0;
        b[6] = 6.0;
        b[12] = 7.0;
        b[18] = 8.0;
        vl[1] = 1.0;
        vl[8] = 1.0;
        vr[1] = 1.0;
        vr[8] = 1.0;

        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "dtgsna_ accepts padded leading dimensions");
        ASSERT_EQ_INT(2, m, "dtgsna_ counts the selected subset");
        ASSERT_EQ_DBL(6.324555320336759, s[0], 1.0e-12, "dtgsna_ computes the first selected reciprocal estimate");
        ASSERT_EQ_DBL(8.944271909999159, s[1], 1.0e-12, "dtgsna_ computes the second selected reciprocal estimate");
        ASSERT_EQ_DBL(-5.0, s[2], 0.0, "dtgsna_ leaves trailing subset outputs untouched");
        ASSERT_EQ_DBL(-7.0, dif[0], 0.0, "dtgsna_ leaves DIF untouched for JOB='E'");
        ASSERT_EQ_DBL(-8.0, dif[1], 0.0, "dtgsna_ leaves DIF untouched for JOB='E'");
        ASSERT_EQ_DBL(-9.0, dif[2], 0.0, "dtgsna_ leaves trailing dif outputs untouched");
    }
}

static void test_dtgsna_rejects_mm_smaller_than_selected_count(void) {
    TEST_CASE("Rejects MM smaller than the selected eigenpair count");
    {
        char job = 'E';
        char howmny = 'S';
        int select[4] = {1, 0, 1, 1};
        int n = 4, lda = 6, ldb = 6, ldvl = 6, ldvr = 6, mm = 2, m = -1, lwork = 4, info = -1;
        double a[24] = {0.0}, b[24] = {0.0}, vl[24] = {0.0}, vr[24] = {0.0};
        double s[4] = {-1.0, -2.0, -3.0, -4.0}, dif[4] = {-5.0, -6.0, -7.0, -8.0}, work[4] = {0.0};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = 1.0;
        a[7] = 2.0;
        a[14] = 3.0;
        a[21] = 4.0;
        b[0] = 5.0;
        b[7] = 6.0;
        b[14] = 7.0;
        b[21] = 8.0;

        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(-15, info, "dtgsna_ rejects MM smaller than the selected eigenpair count");
        ASSERT_EQ_INT(3, m, "dtgsna_ reports the full selected eigenpair count before rejecting MM");
    }
}

static void test_dtgsna_all_eigenpairs_nonunit_layout(void) {
    TEST_CASE("Computes all eigenpairs in a non-unit stride layout");
    {
        char job = 'E';
        char howmny = 'A';
        int select[4] = {0, 0, 0, 0};
        int n = 4, lda = 5, ldb = 5, ldvl = 5, ldvr = 5, mm = 4, m = -1, lwork = 4, info = -1;
        double a[20] = {0.0}, b[20] = {0.0}, vl[20] = {0.0}, vr[20] = {0.0};
        double s[4] = {0.0, 0.0, 0.0, 0.0}, dif[4] = {0.0, 0.0, 0.0, 0.0}, work[4] = {0.0};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = 1.0;
        a[6] = 2.0;
        a[12] = 3.0;
        a[18] = 4.0;
        b[0] = 5.0;
        b[6] = 6.0;
        b[12] = 7.0;
        b[18] = 8.0;
        vl[0] = 1.0;
        vl[6] = 1.0;
        vl[12] = 1.0;
        vl[18] = 1.0;
        vr[0] = 1.0;
        vr[6] = 1.0;
        vr[12] = 1.0;
        vr[18] = 1.0;

        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "dtgsna_ accepts HOWMNY='A' with padded layouts");
        ASSERT_EQ_INT(4, m, "dtgsna_ counts all eigenpairs with padded layouts");
        ASSERT_EQ_DBL(8.944271909999159, s[3], 1.0e-12, "dtgsna_ sets the final reciprocal estimate");
        ASSERT_EQ_DBL(7.615773105863909, s[2], 1.0e-12, "dtgsna_ sets an interior reciprocal estimate");
        ASSERT_EQ_DBL(0.0, dif[2], 0.0, "dtgsna_ leaves DIF untouched for JOB='E'");
    }
}

static void test_dtgsna_rejects_invalid_howmny(void) {
    TEST_CASE("Rejects invalid HOWMNY values");
    {
        char job = 'E';
        char howmny = 'B';
        int select[4] = {1, 0, 1, 0};
        int n = 4, lda = 4, ldb = 4, ldvl = 4, ldvr = 4, mm = 4, m = -1, lwork = 4, info = 0;
        double a[16] = {0.0}, b[16] = {0.0}, vl[16] = {0.0}, vr[16] = {0.0};
        double s[4] = {0.0}, dif[4] = {0.0}, work[4] = {0.0};
        int iwork[4] = {0, 0, 0, 0};

        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(-2, info, "dtgsna_ rejects invalid HOWMNY values");
    }
}

int main(void) {
    srand(42);
    test_dtgsna_selected_subset_nonunit_layout();
    test_dtgsna_rejects_mm_smaller_than_selected_count();
    test_dtgsna_all_eigenpairs_nonunit_layout();
    test_dtgsna_rejects_invalid_howmny();
    print_test_summary("dtgsna_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
