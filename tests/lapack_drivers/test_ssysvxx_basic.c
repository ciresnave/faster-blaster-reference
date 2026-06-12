#include "../test_common.h"

extern void ssysvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                     char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw,
                     float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
                     float *params, float *work, int *iwork, int *info);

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
    float a[1];
    float af[1];
    int ipiv[1];
    float s[1];
    float b[1];
    float x[1];
    float rcond;
    float rpvgrw;
    float berr[1];
    int n_err_bnds;
    float err_bnds_norm[1];
    float err_bnds_comp[1];
    int nparams;
    float params[1];
    float work[8];
    int iwork[4];
    int info;
} ssysvxx_case_t;

static void init_valid_ssysvxx_case(ssysvxx_case_t *tc) {
    *tc = (ssysvxx_case_t){
        .fact = 'N',
        .uplo = 'U',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {4.0F},
        .af = {0.0F},
        .ipiv = {0},
        .s = {1.0F},
        .b = {8.0F},
        .x = {0.0F},
        .rcond = 0.0F,
        .rpvgrw = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .nparams = 0,
        .params = {0.0F},
        .work = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F},
        .iwork = {0, 0, 0, 0},
        .info = -1,
    };
}

static void call_ssysvxx(ssysvxx_case_t *tc) {
    ssysvxx_(&tc->fact, &tc->uplo, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->s,
             tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_ssysvxx_basic(void) {
    TEST_SUITE("ssysvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.fact = 'Q';
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "ssysvxx rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid UPLO");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.uplo = 'Q';
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "ssysvxx rejects unsupported UPLO");
    }

    TEST_CASE("Rejects negative N");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.n = -1;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "ssysvxx rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.nrhs = -1;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "ssysvxx rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.lda = 0;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "ssysvxx rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.ldaf = 0;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "ssysvxx rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for prefactored input");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "ssysvxx rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive scale factors");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Y';
        tc.s[0] = 0.0F;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "ssysvxx rejects nonpositive scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0F;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "ssysvxx rejects short LDB");
        ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "ssysvxx leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0F;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -15, "ssysvxx rejects short LDX");
        ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "ssysvxx leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0F;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "ssysvxx quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "ssysvxx quick return resets EQUED");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "ssysvxx quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "ssysvxx returns success");
        ASSERT_TRUE(tc.equed == 'N', "ssysvxx leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "ssysvxx stores a 1-based pivot index");
        ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-5F, "ssysvxx solves the 1x1 system");
        ASSERT_TRUE(tc.rcond > 0.0F, "ssysvxx reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0F, "ssysvxx reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0F, "ssysvxx reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "ssysvxx reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "ssysvxx reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        ssysvxx_case_t tc;

        init_valid_ssysvxx_case(&tc);
        tc.a[0] = 0.0F;
        tc.b[0] = 1.0F;
        tc.x[0] = 9.0F;
        call_ssysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "ssysvxx reports the singular pivot");
        ASSERT_TRUE(tc.rpvgrw >= 0.0F, "ssysvxx keeps reciprocal pivot growth nonnegative on failure");
        ASSERT_EQ_FLT(tc.x[0], 9.0F, 0.0F, "ssysvxx leaves X unchanged on factorization failure");
    }
}

int main(void) {
    srand(42);
    test_ssysvxx_basic();
    print_test_summary("ssysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
