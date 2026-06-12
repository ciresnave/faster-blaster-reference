/* Deterministic tests for dpbsvx_. */
#include "../test_common.h"

extern void dpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb,
                    char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr,
                    double *berr, double *work, int *iwork, int *info);

static void test_dpbsvx_basic(void) {
    TEST_SUITE("dpbsvx_ basic");

    TEST_CASE("Solves a 2x2 upper-stored banded SPD system with a fresh factorization");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double ab[4] = {0.0, 4.0, 1.0, 3.0};
        double afb[4] = {0.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double b[2] = {6.0, 7.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        dpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dpbsvx_ returns success");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dpbsvx_ solves x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dpbsvx_ solves x[1]");
        ASSERT_EQ_DBL(b[0], 6.0, 0.0, "dpbsvx_ leaves B[0] unchanged");
        ASSERT_EQ_DBL(b[1], 7.0, 0.0, "dpbsvx_ leaves B[1] unchanged");
        ASSERT_EQ_INT(equed, 'N', "dpbsvx_ reports no equilibration for the basic case");
        ASSERT_TRUE(rcond > 0.0, "dpbsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "dpbsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0, "dpbsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "dpbsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-SPD banded matrix");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double ab[4] = {0.0, 1.0, 2.0, 1.0};
        double afb[4] = {0.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double b[2] = {7.0, 3.0};
        double x[2] = {5.0, -4.0};
        double rcond = 3.0;
        double ferr[1] = {1.0};
        double berr[1] = {2.0};
        double work[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        dpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 2, "dpbsvx_ reports the failing second pivot");
        ASSERT_EQ_DBL(x[0], 5.0, 0.0, "dpbsvx_ leaves X[0] unchanged on factorization failure");
        ASSERT_EQ_DBL(x[1], -4.0, 0.0, "dpbsvx_ leaves X[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        double ab[4] = {0.0, 4.0, 1.0, 3.0};
        double afb[4] = {0.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double b[2] = {6.0, 7.0};
        double x[2] = {123.0, -7.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        dpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, -15, "dpbsvx_ reports an invalid solution leading dimension");
        ASSERT_EQ_DBL(x[0], 123.0, 0.0, "dpbsvx_ leaves X[0] unchanged on validation failure");
        ASSERT_EQ_DBL(x[1], -7.0, 0.0, "dpbsvx_ leaves X[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_dpbsvx_basic();
    print_test_summary("dpbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
