/* Deterministic tests for sgesvxx_. */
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
    float a[1];
    float af[1];
    int ipiv[1];
    float r[1];
    float c[1];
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
    float work[4];
    int iwork[1];
    int info;
} sgesvxx_case_t;

static void init_valid_sgesvxx_case(sgesvxx_case_t *tc) {
    *tc = (sgesvxx_case_t){
        .fact = 'N',
        .trans = 'N',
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
        .r = {1.0F},
        .c = {1.0F},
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
        .work = {0.0F, 0.0F, 0.0F, 0.0F},
        .iwork = {0},
        .info = -1,
    };
}

static void call_sgesvxx(sgesvxx_case_t *tc) {
    sgesvxx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
             tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds,
             tc->err_bnds_norm, tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_sgesvxx_basic(void) {
    TEST_SUITE("sgesvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.fact = 'Q';
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "sgesvxx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.trans = 'Q';
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "sgesvxx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.n = -1;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "sgesvxx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.nrhs = -1;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "sgesvxx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.lda = 0;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "sgesvxx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.ldaf = 0;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "sgesvxx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "sgesvxx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0F;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "sgesvxx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0F;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "sgesvxx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0F;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "sgesvxx_ rejects short LDB");
        ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "sgesvxx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0F;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "sgesvxx_ rejects short LDX");
        ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "sgesvxx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0F;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "sgesvxx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "sgesvxx_ quick return resets EQUED");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "sgesvxx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "sgesvxx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "sgesvxx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "sgesvxx_ stores a 1-based pivot index");
        ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-5F, "sgesvxx_ solves the 1x1 system");
        ASSERT_TRUE(tc.rcond > 0.0F, "sgesvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0F, "sgesvxx_ reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0F, "sgesvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "sgesvxx_ reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "sgesvxx_ reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        sgesvxx_case_t tc;

        init_valid_sgesvxx_case(&tc);
        tc.a[0] = 0.0F;
        tc.b[0] = 1.0F;
        call_sgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "sgesvxx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_sgesvxx_basic();
    print_test_summary("sgesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
