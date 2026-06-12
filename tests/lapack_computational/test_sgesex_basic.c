/* Deterministic tests for sgesex_. */
#include "../test_common.h"

typedef struct {
        char trans;
        int n;
        int nrhs;
        int lda;
        int ldaf;
        int ldb;
        int ldx;
        float a[1];
        float af[1];
        int ipiv[1];
        float b[1];
        float x[1];
        float berr[1];
        int n_err_bnds;
        float err_bnds_norm[1];
        float err_bnds_comp[1];
        int nparams;
        float params[1];
        float work[4];
        int iwork[1];
        int info;
} sgesex_case_t;

extern void sgesex_(char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b,
                                        int *ldb, float *x, int *ldx, float *berr, int *n_err_bnds, float *err_bnds_norm,
                                        float *err_bnds_comp, int *nparams, float *params, float *work, int *iwork, int *info);

static void init_valid_sgesex_case(sgesex_case_t *tc) {
        *tc = (sgesex_case_t){
                .trans = 'N',
                .n = 1,
                .nrhs = 1,
                .lda = 1,
                .ldaf = 1,
                .ldb = 1,
                .ldx = 1,
                .a = {4.0F},
                .af = {4.0F},
                .ipiv = {1},
                .b = {8.0F},
                .x = {0.0F},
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

static void call_sgesex(sgesex_case_t *tc) {
        sgesex_(&tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->b, &tc->ldb, tc->x,
                        &tc->ldx, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm, tc->err_bnds_comp, &tc->nparams, tc->params,
                        tc->work, tc->iwork, &tc->info);
}

static void test_sgesex_basic(void) {
        TEST_SUITE("sgesex_ basic");

        TEST_CASE("Rejects invalid TRANS");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.trans = 'Q';
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, -1, "sgesex_ rejects unsupported TRANS");
        }

        TEST_CASE("Rejects negative N");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.n = -1;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, -2, "sgesex_ rejects negative N");
        }

        TEST_CASE("Rejects negative NRHS");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.nrhs = -1;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, -3, "sgesex_ rejects negative NRHS");
        }

        TEST_CASE("Rejects short LDA");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.lda = 0;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, -5, "sgesex_ rejects short LDA");
        }

        TEST_CASE("Rejects short LDAF");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.ldaf = 0;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, -7, "sgesex_ rejects short LDAF");
        }

        TEST_CASE("Rejects short LDB");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.ldb = 0;
                tc.x[0] = 123.0F;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, -9, "sgesex_ rejects short LDB");
                ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "sgesex_ leaves X unchanged on LDB error");
        }

        TEST_CASE("Rejects short LDX");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.ldx = 0;
                tc.x[0] = -77.0F;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, -11, "sgesex_ rejects short LDX");
                ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "sgesex_ leaves X unchanged on LDX error");
        }

        TEST_CASE("Zero-size input preserves BERR");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.n = 0;
                tc.nrhs = 0;
                tc.lda = 0;
                tc.ldaf = 0;
                tc.ldb = 0;
                tc.ldx = 0;
                tc.berr[0] = 7.0F;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, 0, "sgesex_ zero-size succeeds");
                ASSERT_EQ_FLT(tc.berr[0], 7.0F, 0.0F, "sgesex_ zero-size preserves BERR");
        }

        TEST_CASE("Refines a pre-factored 1x1 system exactly");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, 0, "sgesex_ returns success");
                ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-5F, "sgesex_ solves the 1x1 system");
                ASSERT_TRUE(tc.berr[0] >= 0.0F, "sgesex_ reports a nonnegative backward error estimate");
                ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "sgesex_ reports a nonnegative normwise error bound");
                ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "sgesex_ reports a nonnegative componentwise error bound");
        }

        TEST_CASE("Reports a singular pre-factorized 1x1 system");
        {
                sgesex_case_t tc;

                init_valid_sgesex_case(&tc);
                tc.af[0] = 0.0F;
                tc.b[0] = 1.0F;
                call_sgesex(&tc);

                ASSERT_EQ_INT(tc.info, 1, "sgesex_ reports the singular pivot");
        }
}

int main(void) {
    srand(42);
    test_sgesex_basic();
    print_test_summary("sgesex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
