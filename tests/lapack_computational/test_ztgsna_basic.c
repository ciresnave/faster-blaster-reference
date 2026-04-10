/* Deterministic tests for ztgsna_. */
#include "../test_common.h"

extern void ztgsna_(char *job, char *howmny, int *select, int *n, const double _Complex *a, int *lda,
                    const double _Complex *b, int *ldb, const double _Complex *vl, int *ldvl, const double _Complex *vr,
                    int *ldvr, double *s, double *dif, int *mm, int *m, double _Complex *work, int *lwork, int *iwork,
                    int *info);

static void test_ztgsna_basic(void) {
    TEST_SUITE("ztgsna_ basic");

    TEST_CASE("Rejects negative n");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {1};
        int n = -1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = 0;
        double _Complex a[1] = {0.0}, b[1] = {0.0}, vl[1] = {0.0}, vr[1] = {0.0}, work[1] = {0.0};
        double s[1] = {0.0}, dif[1] = {0.0};
        int iwork[1] = {0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-4, info, "ztgsna_ rejects negative n");
    }

    TEST_CASE("Returns m=0 for n=0");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {0};
        int n = 0, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = -1;
        double _Complex a[1] = {0.0}, b[1] = {0.0}, vl[1] = {0.0}, vr[1] = {0.0}, work[1] = {0.0};
        double s[1] = {0.0}, dif[1] = {0.0};
        int iwork[1] = {0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ztgsna_ accepts n=0");
        ASSERT_EQ_INT(0, m, "ztgsna_ returns m=0 for n=0");
    }

    TEST_CASE("Counts all eigenpairs for HOWMNY='A'");
    {
        char job = 'B';
        char howmny = 'A';
        int select[3] = {0, 1, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        double _Complex a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double _Complex b[9] = {4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 6.0};
        double _Complex vl[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex vr[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex work[3] = {0.0, 0.0, 0.0};
        double s[3] = {0.0, 0.0, 0.0}, dif[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ztgsna_ accepts HOWMNY='A'");
        ASSERT_EQ_INT(3, m, "ztgsna_ counts all eigenpairs for HOWMNY='A'");
        ASSERT_EQ_DBL(1.0, s[0], 1.0e-12, "ztgsna_ sets s[0]");
        ASSERT_EQ_DBL(1.0, s[2], 1.0e-12, "ztgsna_ sets s[2]");
        ASSERT_EQ_DBL(1.0, dif[1], 1.0e-12, "ztgsna_ sets dif[1]");
    }

    TEST_CASE("Counts selected eigenpairs for HOWMNY='S'");
    {
        char job = 'B';
        char howmny = 'S';
        int select[3] = {1, 0, 1};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        double _Complex a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double _Complex b[9] = {4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 6.0};
        double _Complex vl[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex vr[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex work[3] = {0.0, 0.0, 0.0};
        double s[3] = {0.0, 0.0, 0.0}, dif[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ztgsna_ accepts HOWMNY='S'");
        ASSERT_EQ_INT(2, m, "ztgsna_ counts selected eigenpairs");
        ASSERT_EQ_DBL(1.0, s[0], 1.0e-12, "ztgsna_ sets first selected reciprocal estimate");
        ASSERT_EQ_DBL(1.0, s[1], 1.0e-12, "ztgsna_ sets second selected reciprocal estimate");
        ASSERT_EQ_DBL(1.0, dif[0], 1.0e-12, "ztgsna_ sets first selected dif");
        ASSERT_EQ_DBL(1.0, dif[1], 1.0e-12, "ztgsna_ sets second selected dif");
    }
}

int main(void) {
    srand(42);
    test_ztgsna_basic();
    print_test_summary("ztgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
