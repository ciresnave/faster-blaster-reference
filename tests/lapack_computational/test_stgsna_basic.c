/* Deterministic tests for stgsna_. */
#include "../test_common.h"

extern void stgsna_(char *job, char *howmny, int *select, int *n, const float *a, int *lda, const float *b, int *ldb,
                    const float *vl, int *ldvl, const float *vr, int *ldvr, float *s, float *dif, int *mm, int *m,
                    float *work, int *lwork, int *iwork, int *info);

static void test_stgsna_basic(void) {
    TEST_SUITE("stgsna_ basic");

    TEST_CASE("Rejects negative n");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {1};
        int n = -1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = 0;
        float a[1] = {0.0F}, b[1] = {0.0F}, vl[1] = {0.0F}, vr[1] = {0.0F}, s[1] = {0.0F}, dif[1] = {0.0F},
              work[1] = {0.0F};
        int iwork[1] = {0};
        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-4, info, "stgsna_ rejects negative n");
    }

    TEST_CASE("Returns m=0 for n=0");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {0};
        int n = 0, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = -1;
        float a[1] = {0.0F}, b[1] = {0.0F}, vl[1] = {0.0F}, vr[1] = {0.0F}, s[1] = {0.0F}, dif[1] = {0.0F},
              work[1] = {0.0F};
        int iwork[1] = {0};
        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "stgsna_ accepts n=0");
        ASSERT_EQ_INT(0, m, "stgsna_ returns m=0 for n=0");
    }

    TEST_CASE("Reports the documented workspace query size");
    {
        char job = 'B';
        char howmny = 'A';
        int select[3] = {0, 1, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = -1, info = -1;
        float a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float b[9] = {4.0F, 0.0F, 0.0F, 0.0F, 5.0F, 0.0F, 0.0F, 0.0F, 6.0F};
        float vl[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float vr[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float s[3] = {0.0F, 0.0F, 0.0F}, dif[3] = {0.0F, 0.0F, 0.0F}, work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "stgsna_ accepts workspace query");
        ASSERT_EQ_INT(3, m, "stgsna_ reports m during workspace query");
        ASSERT_EQ_FLT(46.0F, work[0], 1.0e-6F, "stgsna_ returns the documented workspace query size");
    }

    TEST_CASE("Accepts JOB='V' with minimal eigenvector leading dimensions");
    {
        char job = 'V';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 1, ldvr = 1, mm = 3, m = -1, lwork = 46, info = -1;
        float a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float b[9] = {4.0F, 0.0F, 0.0F, 0.0F, 5.0F, 0.0F, 0.0F, 0.0F, 6.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float s[3] = {-1.0F, -1.0F, -1.0F}, dif[3] = {0.0F, 0.0F, 0.0F}, work[46] = {0.0F};
        int iwork[3] = {0, 0, 0};
        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "stgsna_ accepts minimal ldvl/ldvr for JOB='V'");
        ASSERT_EQ_INT(3, m, "stgsna_ still reports all eigenpairs for JOB='V'");
        ASSERT_EQ_FLT(1.0F, dif[0], 1.0e-6F, "stgsna_ fills dif for JOB='V'");
        ASSERT_EQ_FLT(-1.0F, s[0], 0.0F, "stgsna_ leaves S untouched for JOB='V'");
    }

    TEST_CASE("Computes diagonal real reciprocal eigenvalue condition numbers");
    {
        char job = 'E';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        float a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float b[9] = {4.0F, 0.0F, 0.0F, 0.0F, 5.0F, 0.0F, 0.0F, 0.0F, 6.0F};
        float vl[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float vr[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float s[3] = {0.0F, 0.0F, 0.0F}, dif[3] = {-2.0F, -3.0F, -4.0F}, work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};

        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "stgsna_ accepts diagonal real pencils");
        ASSERT_EQ_INT(3, m, "stgsna_ reports all real eigenpairs");
        ASSERT_EQ_FLT(4.1231055F, s[0], 1.0e-5F, "stgsna_ computes s for the first real eigenpair");
        ASSERT_EQ_FLT(5.3851647F, s[1], 1.0e-5F, "stgsna_ computes s for the second real eigenpair");
        ASSERT_EQ_FLT(6.7082038F, s[2], 1.0e-5F, "stgsna_ computes s for the third real eigenpair");
        ASSERT_EQ_FLT(-2.0F, dif[0], 0.0F, "stgsna_ leaves DIF untouched for JOB='E'");
    }

    TEST_CASE("Computes selected real condition numbers from consecutive eigenvector columns");
    {
        char job = 'E';
        char howmny = 'S';
        int select[3] = {1, 0, 1};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 2, m = -1, lwork = 3, info = -1;
        float a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float b[9] = {4.0F, 0.0F, 0.0F, 0.0F, 5.0F, 0.0F, 0.0F, 0.0F, 6.0F};
        float vl[6] = {1.0F, 0.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float vr[6] = {1.0F, 0.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float s[2] = {0.0F, 0.0F}, dif[2] = {-1.0F, -1.0F}, work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};

        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "stgsna_ accepts selected real eigenpairs");
        ASSERT_EQ_INT(2, m, "stgsna_ counts selected real eigenpairs");
        ASSERT_EQ_FLT(4.1231055F, s[0], 1.0e-5F, "stgsna_ computes the first selected real eigenpair");
        ASSERT_EQ_FLT(6.7082038F, s[1], 1.0e-5F, "stgsna_ computes the second selected real eigenpair");
        ASSERT_EQ_FLT(-1.0F, dif[0], 0.0F, "stgsna_ leaves DIF untouched for selected JOB='E'");
    }

    TEST_CASE("Computes exact N=1 DIF");
    {
        char job = 'V';
        char howmny = 'A';
        int select[1] = {1};
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 22, info = -1;
        float a[1] = {3.0F};
        float b[1] = {4.0F};
        float vl[1] = {0.0F};
        float vr[1] = {0.0F};
        float s[1] = {-1.0F};
        float dif[1] = {0.0F};
        float work[22] = {0.0F};
        int iwork[7] = {0, 0, 0, 0, 0, 0, 0};

        stgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "stgsna_ accepts N=1 DIF queries");
        ASSERT_EQ_INT(1, m, "stgsna_ reports the single eigenpair for N=1");
        ASSERT_EQ_FLT(5.0F, dif[0], 1.0e-6F, "stgsna_ computes exact N=1 DIF");
        ASSERT_EQ_FLT(-1.0F, s[0], 0.0F, "stgsna_ leaves S untouched for JOB='V'");
    }
}

int main(void) {
    srand(42);
    test_stgsna_basic();
    print_test_summary("stgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
