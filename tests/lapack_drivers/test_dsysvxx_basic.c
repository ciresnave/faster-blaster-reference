#include "../test_common.h"

extern void dsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
                     char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw,
                     double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
                     double *params, double *work, int *iwork, int *info);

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
    double a[1];
    double af[1];
    int ipiv[1];
    double s[1];
    double b[1];
    double x[1];
    double rcond;
    double rpvgrw;
    double berr[1];
    int n_err_bnds;
    double err_bnds_norm[1];
    double err_bnds_comp[1];
    int nparams;
    double params[1];
    double work[8];
    int iwork[4];
    int info;
} dsysvxx_case_t;

static void init_valid_dsysvxx_case(dsysvxx_case_t *tc) {
    *tc = (dsysvxx_case_t){
        .fact = 'N',
        .uplo = 'U',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {4.0},
        .af = {0.0},
        .ipiv = {0},
        .s = {1.0},
        .b = {8.0},
        .x = {0.0},
        .rcond = 0.0,
        .rpvgrw = 0.0,
        .berr = {0.0},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0},
        .err_bnds_comp = {0.0},
        .nparams = 0,
        .params = {0.0},
        .work = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        .iwork = {0, 0, 0, 0},
        .info = -1,
    };
}

static void call_dsysvxx(dsysvxx_case_t *tc) {
    dsysvxx_(&tc->fact, &tc->uplo, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->s,
             tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_dsysvxx_basic(void) {
    TEST_SUITE("dsysvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.fact = 'Q';
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "dsysvxx rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid UPLO");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.uplo = 'Q';
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "dsysvxx rejects unsupported UPLO");
    }

    TEST_CASE("Rejects negative N");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.n = -1;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "dsysvxx rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.nrhs = -1;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "dsysvxx rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.lda = 0;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "dsysvxx rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.ldaf = 0;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "dsysvxx rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for prefactored input");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "dsysvxx rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive scale factors");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Y';
        tc.s[0] = 0.0;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "dsysvxx rejects nonpositive scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "dsysvxx rejects short LDB");
        ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dsysvxx leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, -15, "dsysvxx rejects short LDX");
        ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dsysvxx leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dsysvxx quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "dsysvxx quick return resets EQUED");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "dsysvxx quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dsysvxx returns success");
        ASSERT_TRUE(tc.equed == 'N', "dsysvxx leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "dsysvxx stores a 1-based pivot index");
        ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dsysvxx solves the 1x1 system");
        ASSERT_TRUE(tc.rcond > 0.0, "dsysvxx reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0, "dsysvxx reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0, "dsysvxx reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "dsysvxx reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "dsysvxx reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        dsysvxx_case_t tc;

        init_valid_dsysvxx_case(&tc);
        tc.a[0] = 0.0;
        tc.b[0] = 1.0;
        tc.x[0] = 9.0;
        call_dsysvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "dsysvxx reports the singular pivot");
        ASSERT_TRUE(tc.rpvgrw >= 0.0, "dsysvxx keeps reciprocal pivot growth nonnegative on failure");
        ASSERT_EQ_DBL(tc.x[0], 9.0, 0.0, "dsysvxx leaves X unchanged on factorization failure");
    }
}

int main(void) {
    srand(42);
    test_dsysvxx_basic();
    print_test_summary("dsysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
