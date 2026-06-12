
/* Deterministic tests for sposvxx_. */
#include "../test_common.h"

extern void sposvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, char *equed,
                     float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw, float *berr,
                     int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params,
                     float *work, int *iwork, int *info);

static void fill_spd_lower(float *a) {
    a[0] = 4.0F;
    a[1] = 1.0F;
    a[2] = 0.0F;
    a[3] = 5.0F;
}

static void test_sposvxx_basic(void) {
    TEST_SUITE("sposvxx_ basic");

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
        float a[4];
        float af[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 11.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float rpvgrw = 0.0F;
        float berr[1] = {0.0F};
        float err_bnds_norm[1] = {0.0F};
        float err_bnds_comp[1] = {0.0F};
        float params[1] = {0.0F};
        float work[8] = {0.0F};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        sposvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sposvxx_ returns success");
        ASSERT_TRUE(equed == 'N', "sposvxx_ reports no equilibration in the basic case");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "sposvxx_ solves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-5F, "sposvxx_ solves x[1]");
        ASSERT_EQ_FLT(b[0], 6.0F, 0.0F, "sposvxx_ leaves B[0] unchanged");
        ASSERT_EQ_FLT(b[1], 11.0F, 0.0F, "sposvxx_ leaves B[1] unchanged");
        ASSERT_TRUE(rcond > 0.0F, "sposvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "sposvxx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(rpvgrw > 0.0F, "sposvxx_ reports positive reciprocal pivot growth");
        ASSERT_TRUE(berr[0] >= 0.0F, "sposvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(err_bnds_norm[0] >= 0.0F, "sposvxx_ keeps the normwise error bound nonnegative");
        ASSERT_TRUE(err_bnds_comp[0] >= 0.0F, "sposvxx_ keeps the componentwise error bound nonnegative");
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
        float a[1] = {0.0F};
        float af[1] = {0.0F};
        float s[1] = {0.0F};
        float b[1] = {5.0F};
        float x[1] = {7.0F};
        float rcond = 3.0F;
        float rpvgrw = -1.0F;
        float berr[1] = {2.0F};
        float err_bnds_norm[1] = {4.0F};
        float err_bnds_comp[1] = {6.0F};
        float params[1] = {0.0F};
        float work[4] = {0.0F};
        int iwork[1] = {0};

        sposvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, 1, "sposvxx_ reports the failing first pivot");
        ASSERT_EQ_FLT(rpvgrw, 0.0F, 0.0F, "sposvxx_ reports zero reciprocal pivot growth on factorization failure");
        ASSERT_EQ_FLT(x[0], 7.0F, 0.0F, "sposvxx_ leaves X unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 1;
        int ldx = 2;
        int n_err_bnds = 1;
        int nparams = 0;
        int info = 0;
        float a[4];
        float af[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 11.0F};
        float x[2] = {123.0F, -7.0F};
        float rcond = 0.0F;
        float rpvgrw = 0.0F;
        float berr[1] = {0.0F};
        float err_bnds_norm[1] = {0.0F};
        float err_bnds_comp[1] = {0.0F};
        float params[1] = {0.0F};
        float work[8] = {0.0F};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        sposvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(info, -12, "sposvxx_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "sposvxx_ leaves X[0] unchanged on error");
        ASSERT_EQ_FLT(x[1], -7.0F, 0.0F, "sposvxx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_sposvxx_basic();
    print_test_summary("sposvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
