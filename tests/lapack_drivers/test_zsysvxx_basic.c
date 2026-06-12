/* Deterministic tests for zsysvxx_. */
#include "../test_common.h"

extern void zsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
                     int *ldaf, int *ipiv, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x,
                     int *ldx, double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
                     double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork,
                     int *info);

typedef struct {
    char fact;
    char uplo;
    char equed;
    int n;
    int nrhs;
    int lda;
    int ldaf;
    int ldb;
    int ldx;
    double _Complex a[1];
    double _Complex af[1];
    int ipiv[1];
    double s[1];
    double _Complex b[1];
    double _Complex x[1];
    double rcond;
    double rpvgrw;
    double berr[1];
    int n_err_bnds;
    double err_bnds_norm[1];
    double err_bnds_comp[1];
    int nparams;
    double params[1];
    double _Complex work[8];
    double rwork[4];
    int info;
} zsysvxx_case_t;

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void init_valid_zsysvxx_case(zsysvxx_case_t *tc) {
    *tc = (zsysvxx_case_t){
        .fact = 'N',
        .uplo = 'U',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {0},
        .af = {0},
        .ipiv = {0},
        .s = {1.0},
        .b = {0},
        .x = {0},
        .rcond = 0.0,
        .rpvgrw = 0.0,
        .berr = {0.0},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0},
        .err_bnds_comp = {0.0},
        .nparams = 0,
        .params = {0.0},
        .work = {0},
        .rwork = {0.0, 0.0, 0.0, 0.0},
        .info = -1,
    };
    tc->a[0] = make_complex_double(4.0, 0.0);
    tc->af[0] = make_complex_double(0.0, 0.0);
    tc->b[0] = make_complex_double(8.0, 2.0);
    tc->x[0] = make_complex_double(0.0, 0.0);
}

static void call_zsysvxx(zsysvxx_case_t *tc) {
    zsysvxx_(&tc->fact, &tc->uplo, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->s,
             tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_zsysvxx_basic(void) {
    TEST_SUITE("zsysvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.fact = 'Q';
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "zsysvxx rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid UPLO");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.uplo = 'Q';
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "zsysvxx rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED for prefactored input");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "zsysvxx rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive scale factors");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Y';
        tc.s[0] = 0.0;
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "zsysvxx rejects nonpositive scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_complex_double(123.0, -7.0);
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "zsysvxx rejects short LDB");
        ASSERT_EQ_DBL(creal(tc.x[0]), 123.0, 0.0, "zsysvxx leaves X.real unchanged on LDB error");
        ASSERT_EQ_DBL(cimag(tc.x[0]), -7.0, 0.0, "zsysvxx leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_complex_double(-77.0, 5.0);
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -15, "zsysvxx rejects short LDX");
        ASSERT_EQ_DBL(creal(tc.x[0]), -77.0, 0.0, "zsysvxx leaves X.real unchanged on LDX error");
        ASSERT_EQ_DBL(cimag(tc.x[0]), 5.0, 0.0, "zsysvxx leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0;
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zsysvxx quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "zsysvxx quick return resets EQUED");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "zsysvxx quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zsysvxx returns success");
        ASSERT_TRUE(tc.equed == 'N', "zsysvxx leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "zsysvxx stores a 1-based pivot index");
        ASSERT_EQ_DBL(creal(tc.x[0]), 2.0, 1.0e-12, "zsysvxx solves x.real");
        ASSERT_EQ_DBL(cimag(tc.x[0]), 0.5, 1.0e-12, "zsysvxx solves x.imag");
        ASSERT_TRUE(tc.rcond > 0.0, "zsysvxx reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0, "zsysvxx reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0, "zsysvxx reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "zsysvxx reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "zsysvxx reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        zsysvxx_case_t tc;

        init_valid_zsysvxx_case(&tc);
        tc.a[0] = make_complex_double(0.0, 0.0);
        tc.b[0] = make_complex_double(1.0, -3.0);
        tc.x[0] = make_complex_double(7.0, 4.0);
        call_zsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "zsysvxx reports the singular pivot");
        ASSERT_TRUE(tc.rpvgrw >= 0.0, "zsysvxx keeps reciprocal pivot growth nonnegative on failure");
        ASSERT_EQ_DBL(creal(tc.x[0]), 7.0, 0.0, "zsysvxx leaves X.real unchanged on factorization failure");
        ASSERT_EQ_DBL(cimag(tc.x[0]), 4.0, 0.0, "zsysvxx leaves X.imag unchanged on factorization failure");
    }
}

int main(void) {
    srand(42);
    test_zsysvxx_basic();
    print_test_summary("zsysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
