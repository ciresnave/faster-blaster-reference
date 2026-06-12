
/* Deterministic tests for dposvxx_. */
#include "../test_common.h"

extern void dposvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, char *equed,
                     double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw, double *berr,
                     int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params,
                     double *work, int *iwork, int *info);

static void fill_spd_lower(double *a) {
    a[0] = 4.0;
    a[1] = 1.0;
    a[2] = 0.0;
    a[3] = 5.0;
}

static void test_dposvxx_basic(void) {
    TEST_SUITE("dposvxx_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite system with expert outputs");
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
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        double a[4];
        double af[4] = {0.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double b[2] = {6.0, 11.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0;
        double rpvgrw = 0.0;
        double berr[1] = {0.0};
        double err_bnds_norm[1] = {0.0};
        double err_bnds_comp[1] = {0.0};
        double params[1] = {0.0};
        double work[8] = {0.0};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        dposvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dposvxx_ returns success");
        ASSERT_TRUE(equed == 'N', "dposvxx_ reports no equilibration in the basic case");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dposvxx_ solves x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dposvxx_ solves x[1]");
        ASSERT_EQ_DBL(b[0], 6.0, 0.0, "dposvxx_ leaves B[0] unchanged");
        ASSERT_EQ_DBL(b[1], 11.0, 0.0, "dposvxx_ leaves B[1] unchanged");
        ASSERT_TRUE(rcond > 0.0, "dposvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "dposvxx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(rpvgrw > 0.0, "dposvxx_ reports positive reciprocal pivot growth");
        ASSERT_TRUE(berr[0] >= 0.0, "dposvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(err_bnds_norm[0] >= 0.0, "dposvxx_ keeps the normwise error bound nonnegative");
        ASSERT_TRUE(err_bnds_comp[0] >= 0.0, "dposvxx_ keeps the componentwise error bound nonnegative");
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
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        double a[1] = {0.0};
        double af[1] = {0.0};
        double s[1] = {0.0};
        double b[1] = {5.0};
        double x[1] = {7.0};
        double rcond = 3.0;
        double rpvgrw = -1.0;
        double berr[1] = {2.0};
        double err_bnds_norm[1] = {4.0};
        double err_bnds_comp[1] = {6.0};
        double params[1] = {0.0};
        double work[4] = {0.0};
        int iwork[1] = {0};

        dposvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, 1, "dposvxx_ reports the failing first pivot");
        ASSERT_EQ_DBL(rpvgrw, 0.0, 0.0, "dposvxx_ reports zero reciprocal pivot growth on factorization failure");
        ASSERT_EQ_DBL(x[0], 7.0, 0.0, "dposvxx_ leaves X unchanged on factorization failure");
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
        int n_err_bnds = 1;
        int nparams = 0;
        int info = 0;
        double a[4];
        double af[4] = {0.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double b[2] = {6.0, 11.0};
        double x[2] = {123.0, -7.0};
        double rcond = 0.0;
        double rpvgrw = 0.0;
        double berr[1] = {0.0};
        double err_bnds_norm[1] = {0.0};
        double err_bnds_comp[1] = {0.0};
        double params[1] = {0.0};
        double work[8] = {0.0};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        dposvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, -14, "dposvxx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(x[0], 123.0, 0.0, "dposvxx_ leaves X[0] unchanged on error");
        ASSERT_EQ_DBL(x[1], -7.0, 0.0, "dposvxx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dposvxx_basic();
    print_test_summary("dposvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
