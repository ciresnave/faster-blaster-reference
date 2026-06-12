/* Deterministic tests for csysvxx_. */
#include "../test_common.h"

extern void csysvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
                     int *ldaf, int *ipiv, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x,
                     int *ldx, float *rcond, float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm,
                     float *err_bnds_comp, int *nparams, float *params, float _Complex *work, float *rwork, int *info);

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
    float _Complex a[1];
    float _Complex af[1];
    int ipiv[1];
    float s[1];
    float _Complex b[1];
    float _Complex x[1];
    float rcond;
    float rpvgrw;
    float berr[1];
    int n_err_bnds;
    float err_bnds_norm[1];
    float err_bnds_comp[1];
    int nparams;
    float params[1];
    float _Complex work[8];
    float rwork[4];
    int info;
} csysvxx_case_t;

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void init_valid_csysvxx_case(csysvxx_case_t *tc) {
    *tc = (csysvxx_case_t){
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
        .s = {1.0F},
        .b = {0},
        .x = {0},
        .rcond = 0.0F,
        .rpvgrw = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .nparams = 0,
        .params = {0.0F},
        .work = {0},
        .rwork = {0.0F, 0.0F, 0.0F, 0.0F},
        .info = -1,
    };
    tc->a[0] = make_complex_float(4.0F, 0.0F);
    tc->af[0] = make_complex_float(0.0F, 0.0F);
    tc->b[0] = make_complex_float(8.0F, 2.0F);
    tc->x[0] = make_complex_float(0.0F, 0.0F);
}

static void call_csysvxx(csysvxx_case_t *tc) {
    csysvxx_(&tc->fact, &tc->uplo, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->s,
             tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_csysvxx_basic(void) {
    TEST_SUITE("csysvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.fact = 'Q';
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "csysvxx rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid UPLO");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.uplo = 'Q';
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "csysvxx rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED for prefactored input");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "csysvxx rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive scale factors");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Y';
        tc.s[0] = 0.0F;
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "csysvxx rejects nonpositive scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_complex_float(123.0F, -7.0F);
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "csysvxx rejects short LDB");
        ASSERT_EQ_FLT(crealf(tc.x[0]), 123.0F, 0.0F, "csysvxx leaves X.real unchanged on LDB error");
        ASSERT_EQ_FLT(cimagf(tc.x[0]), -7.0F, 0.0F, "csysvxx leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_complex_float(-77.0F, 5.0F);
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -15, "csysvxx rejects short LDX");
        ASSERT_EQ_FLT(crealf(tc.x[0]), -77.0F, 0.0F, "csysvxx leaves X.real unchanged on LDX error");
        ASSERT_EQ_FLT(cimagf(tc.x[0]), 5.0F, 0.0F, "csysvxx leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0F;
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "csysvxx quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "csysvxx quick return resets EQUED");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "csysvxx quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "csysvxx returns success");
        ASSERT_TRUE(tc.equed == 'N', "csysvxx leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "csysvxx stores a 1-based pivot index");
        ASSERT_EQ_FLT(crealf(tc.x[0]), 2.0F, 1.0e-5F, "csysvxx solves x.real");
        ASSERT_EQ_FLT(cimagf(tc.x[0]), 0.5F, 1.0e-5F, "csysvxx solves x.imag");
        ASSERT_TRUE(tc.rcond > 0.0F, "csysvxx reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0F, "csysvxx reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0F, "csysvxx reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "csysvxx reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "csysvxx reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        csysvxx_case_t tc;

        init_valid_csysvxx_case(&tc);
        tc.a[0] = make_complex_float(0.0F, 0.0F);
        tc.b[0] = make_complex_float(1.0F, -3.0F);
        tc.x[0] = make_complex_float(7.0F, 4.0F);
        call_csysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "csysvxx reports the singular pivot");
        ASSERT_TRUE(tc.rpvgrw >= 0.0F, "csysvxx keeps reciprocal pivot growth nonnegative on failure");
        ASSERT_EQ_FLT(crealf(tc.x[0]), 7.0F, 0.0F, "csysvxx leaves X.real unchanged on factorization failure");
        ASSERT_EQ_FLT(cimagf(tc.x[0]), 4.0F, 0.0F, "csysvxx leaves X.imag unchanged on factorization failure");
    }
}

int main(void) {
    srand(42);
    test_csysvxx_basic();
    print_test_summary("csysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
