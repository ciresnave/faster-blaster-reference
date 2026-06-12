/* Deterministic tests for dtgsna_. */
#include "../test_common.h"

extern void dtgsna_(char *job, char *howmny, int *select, int *n, const double *a, int *lda, const double *b, int *ldb,
                    const double *vl, int *ldvl, const double *vr, int *ldvr, double *s, double *dif, int *mm, int *m,
                    double *work, int *lwork, int *iwork, int *info);

static void test_dtgsna_basic(void) {
    TEST_SUITE("dtgsna_ basic");

    TEST_CASE("Rejects negative n");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {1};
        int n = -1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = 0;
        double a[1] = {0.0}, b[1] = {0.0}, vl[1] = {0.0}, vr[1] = {0.0}, s[1] = {0.0}, dif[1] = {0.0}, work[1] = {0.0};
        int iwork[1] = {0};
        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-4, info, "dtgsna_ rejects negative n");
    }

    TEST_CASE("Returns m=0 for n=0");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {0};
        int n = 0, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = -1;
        double a[1] = {0.0}, b[1] = {0.0}, vl[1] = {0.0}, vr[1] = {0.0}, s[1] = {0.0}, dif[1] = {0.0}, work[1] = {0.0};
        int iwork[1] = {0};
        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "dtgsna_ accepts n=0");
        ASSERT_EQ_INT(0, m, "dtgsna_ returns m=0 for n=0");
    }

    TEST_CASE("Reports the documented workspace query size");
    {
        char job = 'B';
        char howmny = 'A';
        int select[3] = {0, 1, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = -1, info = -1;
        double a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double b[9] = {4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 6.0};
        double vl[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double vr[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double s[3] = {0.0, 0.0, 0.0}, dif[3] = {0.0, 0.0, 0.0}, work[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "dtgsna_ accepts workspace query");
        ASSERT_EQ_INT(3, m, "dtgsna_ reports m during workspace query");
        ASSERT_EQ_DBL(46.0, work[0], 1.0e-12, "dtgsna_ returns the documented workspace query size");
    }

    TEST_CASE("Accepts JOB='V' with minimal eigenvector leading dimensions");
    {
        char job = 'V';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 1, ldvr = 1, mm = 3, m = -1, lwork = 46, info = -1;
        double a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double b[9] = {4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 6.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double s[3] = {-1.0, -1.0, -1.0}, dif[3] = {0.0, 0.0, 0.0}, work[46] = {0.0};
        int iwork[3] = {0, 0, 0};
        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "dtgsna_ accepts minimal ldvl/ldvr for JOB='V'");
        ASSERT_EQ_INT(3, m, "dtgsna_ still reports all eigenpairs for JOB='V'");
        ASSERT_EQ_DBL(1.0, dif[0], 1.0e-12, "dtgsna_ fills dif for JOB='V'");
        ASSERT_EQ_DBL(-1.0, s[0], 0.0, "dtgsna_ leaves S untouched for JOB='V'");
    }

    TEST_CASE("Computes diagonal real reciprocal eigenvalue condition numbers");
    {
        char job = 'E';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        double a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double b[9] = {4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 6.0};
        double vl[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double vr[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double s[3] = {0.0, 0.0, 0.0}, dif[3] = {-2.0, -3.0, -4.0}, work[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};

        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "dtgsna_ accepts diagonal real pencils");
        ASSERT_EQ_INT(3, m, "dtgsna_ reports all real eigenpairs");
        ASSERT_EQ_DBL(4.123105625617661, s[0], 1.0e-12, "dtgsna_ computes s for the first real eigenpair");
        ASSERT_EQ_DBL(5.385164807134504, s[1], 1.0e-12, "dtgsna_ computes s for the second real eigenpair");
        ASSERT_EQ_DBL(6.708203932499369, s[2], 1.0e-12, "dtgsna_ computes s for the third real eigenpair");
        ASSERT_EQ_DBL(-2.0, dif[0], 0.0, "dtgsna_ leaves DIF untouched for JOB='E'");
    }

    TEST_CASE("Computes selected real condition numbers from consecutive eigenvector columns");
    {
        char job = 'E';
        char howmny = 'S';
        int select[3] = {1, 0, 1};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 2, m = -1, lwork = 3, info = -1;
        double a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double b[9] = {4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 6.0};
        double vl[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 1.0};
        double vr[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 1.0};
        double s[2] = {0.0, 0.0}, dif[2] = {-1.0, -1.0}, work[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};

        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "dtgsna_ accepts selected real eigenpairs");
        ASSERT_EQ_INT(2, m, "dtgsna_ counts selected real eigenpairs");
        ASSERT_EQ_DBL(4.123105625617661, s[0], 1.0e-12, "dtgsna_ computes the first selected real eigenpair");
        ASSERT_EQ_DBL(6.708203932499369, s[1], 1.0e-12, "dtgsna_ computes the second selected real eigenpair");
        ASSERT_EQ_DBL(-1.0, dif[0], 0.0, "dtgsna_ leaves DIF untouched for selected JOB='E'");
    }

    TEST_CASE("Computes exact N=1 DIF");
    {
        char job = 'V';
        char howmny = 'A';
        int select[1] = {1};
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 22, info = -1;
        double a[1] = {3.0};
        double b[1] = {4.0};
        double vl[1] = {0.0};
        double vr[1] = {0.0};
        double s[1] = {-1.0};
        double dif[1] = {0.0};
        double work[22] = {0.0};
        int iwork[7] = {0, 0, 0, 0, 0, 0, 0};

        dtgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "dtgsna_ accepts N=1 DIF queries");
        ASSERT_EQ_INT(1, m, "dtgsna_ reports the single eigenpair for N=1");
        ASSERT_EQ_DBL(5.0, dif[0], 1.0e-12, "dtgsna_ computes exact N=1 DIF");
        ASSERT_EQ_DBL(-1.0, s[0], 0.0, "dtgsna_ leaves S untouched for JOB='V'");
    }
}

int main(void) {
    srand(42);
    test_dtgsna_basic();
    print_test_summary("dtgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
