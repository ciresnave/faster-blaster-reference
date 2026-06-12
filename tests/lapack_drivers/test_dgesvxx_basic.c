/* Deterministic tests for dgesvxx_. */
#include "../test_common.h"
#include <blas_reference.h>

typedef struct {
    char fact;
    char trans;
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
    double r[1];
    double c[1];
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
    double work[4];
    int iwork[1];
    int info;
} dgesvxx_case_t;

static void init_valid_dgesvxx_case(dgesvxx_case_t *tc) {
    *tc = (dgesvxx_case_t){
        .fact = 'N',
        .trans = 'N',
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
        .r = {1.0},
        .c = {1.0},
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
        .work = {0.0, 0.0, 0.0, 0.0},
        .iwork = {0},
        .info = -1,
    };
}

static void call_dgesvxx(dgesvxx_case_t *tc) {
    dgesvxx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
             tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds,
             tc->err_bnds_norm, tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_dgesvxx_basic(void) {
    TEST_SUITE("dgesvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.fact = 'Q';
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "dgesvxx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.trans = 'Q';
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "dgesvxx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.n = -1;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "dgesvxx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.nrhs = -1;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "dgesvxx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.lda = 0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "dgesvxx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.ldaf = 0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "dgesvxx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "dgesvxx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "dgesvxx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "dgesvxx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "dgesvxx_ rejects short LDB");
        ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dgesvxx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "dgesvxx_ rejects short LDX");
        ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dgesvxx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dgesvxx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "dgesvxx_ quick return resets EQUED");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "dgesvxx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dgesvxx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "dgesvxx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "dgesvxx_ stores a 1-based pivot index");
        ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dgesvxx_ solves the 1x1 system");
        ASSERT_TRUE(tc.rcond > 0.0, "dgesvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0, "dgesvxx_ reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0, "dgesvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "dgesvxx_ reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "dgesvxx_ reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        dgesvxx_case_t tc;

        init_valid_dgesvxx_case(&tc);
        tc.a[0] = 0.0;
        tc.b[0] = 1.0;
        call_dgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "dgesvxx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_dgesvxx_basic();
    print_test_summary("dgesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
