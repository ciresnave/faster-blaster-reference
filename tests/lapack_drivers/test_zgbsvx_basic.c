
/* Deterministic tests for zgbsvx_. */
#include "../test_common.h"

typedef struct {
    double r;
    double i;
} lapack_complex_double;

extern void zgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, lapack_complex_double *ab, int *ldab,
                    lapack_complex_double *afb, int *ldafb, int *ipiv, char *equed, double *r_vec, double *c_vec,
                    lapack_complex_double *b, int *ldb, lapack_complex_double *x, int *ldx, double *rcond, double *ferr,
                    double *berr, lapack_complex_double *work, double *rwork, int *info);

static lapack_complex_double make_complex_double(double real_part, double imag_part) {
    lapack_complex_double value;

    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void fill_reference_band(lapack_complex_double *ab) {
    memset(ab, 0, 9 * sizeof(*ab));
    ab[1] = make_complex_double(4.0, 0.0);
    ab[2] = make_complex_double(2.0, 0.0);
    ab[3] = make_complex_double(1.0, 0.0);
    ab[4] = make_complex_double(5.0, 0.0);
    ab[5] = make_complex_double(3.0, 0.0);
    ab[6] = make_complex_double(1.0, 0.0);
    ab[7] = make_complex_double(6.0, 0.0);
}

static void test_zgbsvx_basic(void) {
    TEST_SUITE("zgbsvx_ basic");

    TEST_CASE("Solves a 3x3 complex banded system with a fresh factorization");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 3;
        int ldafb = 4;
        int ldb = 3;
        int ldx = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        lapack_complex_double ab[9];
        lapack_complex_double afb[12] = {0};
        double r_vec[3] = {0.0, 0.0, 0.0};
        double c_vec[3] = {0.0, 0.0, 0.0};
        lapack_complex_double b[3] = {
            make_complex_double(6.0, 3.0),
            make_complex_double(11.0, -1.0),
            make_complex_double(0.0, 9.0),
        };
        lapack_complex_double x[3] = {0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        lapack_complex_double work[6] = {0};
        double rwork[3] = {0.0, 0.0, 0.0};

        fill_reference_band(ab);
        zgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zgbsvx_ returns success");
        ASSERT_TRUE(equed == 'N', "zgbsvx_ leaves EQUED as N when no equilibration is requested");
        ASSERT_EQ_DBL(x[0].r, 1.0, 1.0e-12, "zgbsvx_ solves x[0].real");
        ASSERT_EQ_DBL(x[0].i, 1.0, 1.0e-12, "zgbsvx_ solves x[0].imag");
        ASSERT_EQ_DBL(x[1].r, 2.0, 1.0e-12, "zgbsvx_ solves x[1].real");
        ASSERT_EQ_DBL(x[1].i, -1.0, 1.0e-12, "zgbsvx_ solves x[1].imag");
        ASSERT_EQ_DBL(x[2].r, -1.0, 1.0e-12, "zgbsvx_ solves x[2].real");
        ASSERT_EQ_DBL(x[2].i, 2.0, 1.0e-12, "zgbsvx_ solves x[2].imag");
        ASSERT_TRUE(rcond > 0.0, "zgbsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "zgbsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0, "zgbsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "zgbsvx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(rwork[0] > 0.0, "zgbsvx_ stores a positive reciprocal pivot-growth estimate");
    }

    TEST_CASE("Reports a singular 1x1 banded system");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int ldab = 1;
        int ldafb = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {0};
        lapack_complex_double ab[1] = {make_complex_double(0.0, 0.0)};
        lapack_complex_double afb[1] = {make_complex_double(0.0, 0.0)};
        double r_vec[1] = {0.0};
        double c_vec[1] = {0.0};
        lapack_complex_double b[1] = {make_complex_double(5.0, -2.0)};
        lapack_complex_double x[1] = {make_complex_double(7.0, 4.0)};
        double rcond = 3.0;
        double ferr[1] = {1.0};
        double berr[1] = {2.0};
        lapack_complex_double work[2] = {0};
        double rwork[1] = {0.0};

        zgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "zgbsvx_ reports a singular pivot");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zgbsvx_ reports zero reciprocal condition estimate for singular input");
        ASSERT_EQ_DBL(x[0].r, 7.0, 0.0, "zgbsvx_ leaves X.real unchanged when factorization fails");
        ASSERT_EQ_DBL(x[0].i, 4.0, 0.0, "zgbsvx_ leaves X.imag unchanged when factorization fails");
        ASSERT_TRUE(rwork[0] > 0.0, "zgbsvx_ stores a pivot-growth estimate on singular input");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 3;
        int ldafb = 4;
        int ldb = 3;
        int ldx = 2;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        lapack_complex_double ab[9];
        lapack_complex_double afb[12] = {0};
        double r_vec[3] = {0.0, 0.0, 0.0};
        double c_vec[3] = {0.0, 0.0, 0.0};
        lapack_complex_double b[3] = {
            make_complex_double(6.0, 3.0),
            make_complex_double(11.0, -1.0),
            make_complex_double(0.0, 9.0),
        };
        lapack_complex_double x[3] = {
            make_complex_double(123.0, -7.0),
            make_complex_double(5.0, 6.0),
            make_complex_double(-1.0, 2.0),
        };
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        lapack_complex_double work[6] = {0};
        double rwork[3] = {0.0, 0.0, 0.0};

        fill_reference_band(ab);
        zgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -18, "zgbsvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(x[0].r, 123.0, 0.0, "zgbsvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_DBL(x[0].i, -7.0, 0.0, "zgbsvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_DBL(x[1].r, 5.0, 0.0, "zgbsvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_DBL(x[1].i, 6.0, 0.0, "zgbsvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zgbsvx_basic();
    print_test_summary("zgbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
