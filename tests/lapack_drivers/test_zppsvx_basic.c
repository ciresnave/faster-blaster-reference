
/* Deterministic tests for zppsvx_. */
#include "../test_common.h"

typedef struct {
    double r;
    double i;
} lapack_complex_double;

extern void zppsvx_(char *fact, char *uplo, int *n, int *nrhs, lapack_complex_double *ap, lapack_complex_double *afp,
                    char *equed, double *s, lapack_complex_double *b, int *ldb, lapack_complex_double *x, int *ldx,
                    double *rcond, double *ferr, double *berr, lapack_complex_double *work, double *rwork, int *info);

static lapack_complex_double make_complex_double(double real_part, double imag_part) {
    lapack_complex_double value;

    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void test_zppsvx_basic(void) {
    TEST_SUITE("zppsvx_ basic");

    TEST_CASE("Solves a 2x2 upper-packed Hermitian positive definite system with a fresh factorization");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        lapack_complex_double ap[3] = {
            make_complex_double(4.0, 0.0),
            make_complex_double(1.0, -1.0),
            make_complex_double(3.0, 0.0),
        };
        lapack_complex_double afp[3] = {0};
        double s[2] = {0.0, 0.0};
        lapack_complex_double b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(6.0, -1.0),
        };
        lapack_complex_double x[2] = {0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        lapack_complex_double work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zppsvx_ returns success");
        ASSERT_EQ_DBL(x[0].r, 1.0, 1.0e-12, "zppsvx_ solves x[0].real");
        ASSERT_EQ_DBL(x[0].i, 1.0, 1.0e-12, "zppsvx_ solves x[0].imag");
        ASSERT_EQ_DBL(x[1].r, 2.0, 1.0e-12, "zppsvx_ solves x[1].real");
        ASSERT_EQ_DBL(x[1].i, -1.0, 1.0e-12, "zppsvx_ solves x[1].imag");
        ASSERT_EQ_DBL(b[0].r, 5.0, 0.0, "zppsvx_ leaves B[0].real unchanged");
        ASSERT_EQ_DBL(b[0].i, 1.0, 0.0, "zppsvx_ leaves B[0].imag unchanged");
        ASSERT_EQ_DBL(b[1].r, 6.0, 0.0, "zppsvx_ leaves B[1].real unchanged");
        ASSERT_EQ_DBL(b[1].i, -1.0, 0.0, "zppsvx_ leaves B[1].imag unchanged");
        ASSERT_EQ_INT(equed, 'N', "zppsvx_ reports no equilibration for the basic case");
        ASSERT_TRUE(rcond > 0.0, "zppsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "zppsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0, "zppsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "zppsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reports a factorization failure for a non-HPD packed matrix");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        lapack_complex_double ap[3] = {
            make_complex_double(1.0, 0.0),
            make_complex_double(2.0, 0.0),
            make_complex_double(1.0, 0.0),
        };
        lapack_complex_double afp[3] = {0};
        double s[2] = {0.0, 0.0};
        lapack_complex_double b[2] = {
            make_complex_double(7.0, -2.0),
            make_complex_double(3.0, 1.0),
        };
        lapack_complex_double x[2] = {
            make_complex_double(11.0, 4.0),
            make_complex_double(-5.0, 2.0),
        };
        double rcond = 3.0;
        double ferr[1] = {1.0};
        double berr[1] = {2.0};
        lapack_complex_double work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 2, "zppsvx_ reports the failing second pivot");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zppsvx_ reports zero reciprocal condition estimate on factorization failure");
        ASSERT_EQ_DBL(b[0].r, 7.0, 0.0, "zppsvx_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_DBL(b[0].i, -2.0, 0.0, "zppsvx_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_DBL(b[1].r, 3.0, 0.0, "zppsvx_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_DBL(b[1].i, 1.0, 0.0, "zppsvx_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        lapack_complex_double ap[3] = {
            make_complex_double(4.0, 0.0),
            make_complex_double(1.0, -1.0),
            make_complex_double(3.0, 0.0),
        };
        lapack_complex_double afp[3] = {0};
        double s[2] = {0.0, 0.0};
        lapack_complex_double b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(6.0, -1.0),
        };
        lapack_complex_double x[2] = {
            make_complex_double(123.0, -7.0),
            make_complex_double(5.0, 6.0),
        };
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        lapack_complex_double work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -12, "zppsvx_ reports an invalid solution leading dimension");
        ASSERT_EQ_DBL(x[0].r, 123.0, 0.0, "zppsvx_ leaves X[0].real unchanged on validation failure");
        ASSERT_EQ_DBL(x[0].i, -7.0, 0.0, "zppsvx_ leaves X[0].imag unchanged on validation failure");
        ASSERT_EQ_DBL(x[1].r, 5.0, 0.0, "zppsvx_ leaves X[1].real unchanged on validation failure");
        ASSERT_EQ_DBL(x[1].i, 6.0, 0.0, "zppsvx_ leaves X[1].imag unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_zppsvx_basic();
    print_test_summary("zppsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
