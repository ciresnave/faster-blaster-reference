
/* Deterministic tests for dposvx_. */
#include "../test_common.h"

extern void dposvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, char *equed,
                    double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr,
                    double *work, int *iwork, int *info);

static void fill_spd_lower(double *a) {
    a[0] = 4.0;
    a[1] = 1.0;
    a[2] = 0.0;
    a[3] = 5.0;
}

static void test_dposvx_basic(void) {
    TEST_SUITE("dposvx_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite system with a fresh factorization");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double a[4];
        double af[4] = {0.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double b[2] = {6.0, 11.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        dposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "dposvx_ returns success");
        ASSERT_TRUE(equed == 'N', "dposvx_ leaves EQUED as N when no equilibration is requested");
        ASSERT_EQ_DBL(s[0], 1.0, 0.0, "dposvx_ initializes S[0] to 1 without equilibration");
        ASSERT_EQ_DBL(s[1], 1.0, 0.0, "dposvx_ initializes S[1] to 1 without equilibration");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dposvx_ solves x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dposvx_ solves x[1]");
        ASSERT_TRUE(rcond > 0.0, "dposvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "dposvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0, "dposvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "dposvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reports a non-SPD factorization failure");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double a[1] = {0.0};
        double af[1] = {0.0};
        double s[1] = {0.0};
        double b[1] = {5.0};
        double x[1] = {7.0};
        double rcond = 3.0;
        double ferr[1] = {1.0};
        double berr[1] = {2.0};
        double work[2] = {0.0, 0.0};
        int iwork[1] = {0};

        dposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 1, "dposvx_ reports the failing first pivot");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dposvx_ reports zero reciprocal condition estimate on factorization failure");
        ASSERT_EQ_DBL(x[0], 7.0, 0.0, "dposvx_ leaves X unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        double a[4];
        double af[4] = {0.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double b[2] = {6.0, 11.0};
        double x[2] = {123.0, -7.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        dposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work,
                iwork, &info);

        ASSERT_EQ_INT(info, -14, "dposvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(x[0], 123.0, 0.0, "dposvx_ leaves X[0] unchanged on error");
        ASSERT_EQ_DBL(x[1], -7.0, 0.0, "dposvx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dposvx_basic();
    print_test_summary("dposvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
