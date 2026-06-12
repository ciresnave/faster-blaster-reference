
/* Deterministic tests for chesvxx_. */
#include "../test_common.h"

extern void chesvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
                     int *ldaf, int *ipiv, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x,
                     int *ldx, float *rcond, float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm,
                     float *err_bnds_comp, int *nparams, float *params, float _Complex *work, float *rwork, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_chesvxx_basic(void) {
    TEST_SUITE("chesvxx_ basic");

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
        float _Complex a[1] = {make_complex_float(2.0F, 0.0F)};
        float _Complex af[1] = {make_complex_float(0.0F, 0.0F)};
        float s[1] = {1.0F};
        float _Complex b[1] = {make_complex_float(10.0F, 2.0F)};
        float _Complex x[1] = {make_complex_float(0.0F, 0.0F)};
        float rcond = 0.0F;
        float rpvgrw = 0.0F;
        float berr[1] = {0.0F};
        float err_bnds_norm[1] = {0.0F};
        float err_bnds_comp[1] = {0.0F};
        float params[1] = {0.0F};
        float _Complex work[8] = {0};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        chesvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "chesvxx_ returns success");
        ASSERT_TRUE(equed == 'N', "chesvxx_ reports no equilibration in the basic case");
        ASSERT_EQ_FLT(__real__ x[0], 5.0F, 1.0e-5F, "chesvxx_ solves x.real");
        ASSERT_EQ_FLT(__imag__ x[0], 1.0F, 1.0e-5F, "chesvxx_ solves x.imag");
        ASSERT_EQ_FLT(__real__ b[0], 10.0F, 0.0F, "chesvxx_ leaves B.real unchanged");
        ASSERT_EQ_FLT(__imag__ b[0], 2.0F, 0.0F, "chesvxx_ leaves B.imag unchanged");
        ASSERT_TRUE(rcond > 0.0F, "chesvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "chesvxx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(rpvgrw > 0.0F, "chesvxx_ reports positive reciprocal pivot growth");
        ASSERT_TRUE(berr[0] >= 0.0F, "chesvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(err_bnds_norm[0] >= 0.0F, "chesvxx_ keeps the normwise error bound nonnegative");
        ASSERT_TRUE(err_bnds_comp[0] >= 0.0F, "chesvxx_ keeps the componentwise error bound nonnegative");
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
        float _Complex a[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex af[1] = {make_complex_float(0.0F, 0.0F)};
        float s[1] = {1.0F};
        float _Complex b[1] = {make_complex_float(5.0F, -2.0F)};
        float _Complex x[1] = {make_complex_float(7.0F, 4.0F)};
        float rcond = 3.0F;
        float rpvgrw = -1.0F;
        float berr[1] = {2.0F};
        float err_bnds_norm[1] = {4.0F};
        float err_bnds_comp[1] = {6.0F};
        float params[1] = {0.0F};
        float _Complex work[8] = {0};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        chesvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "chesvxx_ reports the failing first pivot");
        ASSERT_TRUE(rpvgrw >= 0.0F, "chesvxx_ keeps reciprocal pivot growth nonnegative on factorization failure");
        ASSERT_EQ_FLT(__real__ x[0], 7.0F, 0.0F, "chesvxx_ leaves X.real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__ x[0], 4.0F, 0.0F, "chesvxx_ leaves X.imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 0;
        int ldx = 1;
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = 0;
        float _Complex a[1] = {make_complex_float(2.0F, 0.0F)};
        float _Complex af[1] = {make_complex_float(0.0F, 0.0F)};
        float s[1] = {1.0F};
        float _Complex b[1] = {make_complex_float(10.0F, 2.0F)};
        float _Complex x[1] = {make_complex_float(123.0F, -7.0F)};
        float rcond = 0.0F;
        float rpvgrw = 0.0F;
        float berr[1] = {0.0F};
        float err_bnds_norm[1] = {0.0F};
        float err_bnds_comp[1] = {0.0F};
        float params[1] = {0.0F};
        float _Complex work[8] = {0};
        float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        chesvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

        ASSERT_EQ_INT(info, -12, "chesvxx_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(__real__ x[0], 123.0F, 0.0F, "chesvxx_ leaves X.real unchanged on error");
        ASSERT_EQ_FLT(__imag__ x[0], -7.0F, 0.0F, "chesvxx_ leaves X.imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_chesvxx_basic();
    print_test_summary("chesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
