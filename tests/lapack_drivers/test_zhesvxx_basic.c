
/* Deterministic tests for zhesvxx_. */
#include "../test_common.h"

extern void zhesvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
                     int *ldaf, int *ipiv, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x,
                     int *ldx, double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
                     double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork,
                     int *info);

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_zhesvxx_basic(void) {
    TEST_SUITE("zhesvxx_ basic");

    TEST_CASE("Solves a 1x1 Hermitian indefinite system with expert outputs");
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
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        double _Complex a[1] = {make_complex_double(2.0, 0.0)};
        double _Complex af[1] = {make_complex_double(0.0, 0.0)};
        double s[1] = {1.0};
        double _Complex b[1] = {make_complex_double(10.0, 2.0)};
        double _Complex x[1] = {make_complex_double(0.0, 0.0)};
        double rcond = 0.0;
        double rpvgrw = 0.0;
        double berr[1] = {0.0};
        double err_bnds_norm[1] = {0.0};
        double err_bnds_comp[1] = {0.0};
        double params[1] = {0.0};
        double _Complex work[8] = {0};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};

        zhesvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zhesvxx_ returns success");
        ASSERT_TRUE(equed == 'N', "zhesvxx_ reports no equilibration in the basic case");
        ASSERT_EQ_DBL(__real__ x[0], 5.0, 1.0e-12, "zhesvxx_ solves x.real");
        ASSERT_EQ_DBL(__imag__ x[0], 1.0, 1.0e-12, "zhesvxx_ solves x.imag");
        ASSERT_EQ_DBL(__real__ b[0], 10.0, 0.0, "zhesvxx_ leaves B.real unchanged");
        ASSERT_EQ_DBL(__imag__ b[0], 2.0, 0.0, "zhesvxx_ leaves B.imag unchanged");
        ASSERT_TRUE(rcond > 0.0, "zhesvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "zhesvxx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(rpvgrw > 0.0, "zhesvxx_ reports positive reciprocal pivot growth");
        ASSERT_TRUE(berr[0] >= 0.0, "zhesvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(err_bnds_norm[0] >= 0.0, "zhesvxx_ keeps the normwise error bound nonnegative");
        ASSERT_TRUE(err_bnds_comp[0] >= 0.0, "zhesvxx_ keeps the componentwise error bound nonnegative");
    }

    TEST_CASE("Reports a singular factorization failure");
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
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        double _Complex a[1] = {make_complex_double(0.0, 0.0)};
        double _Complex af[1] = {make_complex_double(0.0, 0.0)};
        double s[1] = {1.0};
        double _Complex b[1] = {make_complex_double(5.0, -2.0)};
        double _Complex x[1] = {make_complex_double(7.0, 4.0)};
        double rcond = 3.0;
        double rpvgrw = -1.0;
        double berr[1] = {2.0};
        double err_bnds_norm[1] = {4.0};
        double err_bnds_comp[1] = {6.0};
        double params[1] = {0.0};
        double _Complex work[8] = {0};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};

        zhesvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "zhesvxx_ reports the failing first pivot");
        ASSERT_EQ_DBL(rpvgrw, 0.0, 0.0, "zhesvxx_ reports zero reciprocal pivot growth on factorization failure");
        ASSERT_EQ_DBL(__real__ x[0], 7.0, 0.0, "zhesvxx_ leaves X.real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__ x[0], 4.0, 0.0, "zhesvxx_ leaves X.imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 0;
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = 0;
        double _Complex a[1] = {make_complex_double(2.0, 0.0)};
        double _Complex af[1] = {make_complex_double(0.0, 0.0)};
        double s[1] = {1.0};
        double _Complex b[1] = {make_complex_double(10.0, 2.0)};
        double _Complex x[1] = {make_complex_double(123.0, -7.0)};
        double rcond = 0.0;
        double rpvgrw = 0.0;
        double berr[1] = {0.0};
        double err_bnds_norm[1] = {0.0};
        double err_bnds_comp[1] = {0.0};
        double params[1] = {0.0};
        double _Complex work[8] = {0};
        double rwork[4] = {0.0, 0.0, 0.0, 0.0};

        zhesvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

        ASSERT_EQ_INT(info, -14, "zhesvxx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(__real__ x[0], 123.0, 0.0, "zhesvxx_ leaves X.real unchanged on error");
        ASSERT_EQ_DBL(__imag__ x[0], -7.0, 0.0, "zhesvxx_ leaves X.imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zhesvxx_basic();
    print_test_summary("zhesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
