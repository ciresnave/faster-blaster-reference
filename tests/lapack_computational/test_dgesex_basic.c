/* Deterministic tests for dgesex_. */
#include "../test_common.h"

typedef struct {
        char trans;
        int n;
        int nrhs;
        int lda;
        int ldaf;
        int ldb;
        int ldx;
        double a[1];
        double af[1];
        int ipiv[1];
        double b[1];
        double x[1];
        double berr[1];
        int n_err_bnds;
        double err_bnds_norm[1];
        double err_bnds_comp[1];
        int nparams;
        double params[1];
        double work[4];
        int iwork[1];
        int info;
} dgesex_case_t;

extern void dgesex_(char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv, double *b,
                                        int *ldb, double *x, int *ldx, double *berr, int *n_err_bnds, double *err_bnds_norm,
                                        double *err_bnds_comp, int *nparams, double *params, double *work, int *iwork, int *info);

static void init_valid_dgesex_case(dgesex_case_t *tc) {
        *tc = (dgesex_case_t){
                .trans = 'N',
                .n = 1,
                .nrhs = 1,
                .lda = 1,
                .ldaf = 1,
                .ldb = 1,
                .ldx = 1,
                .a = {4.0},
                .af = {4.0},
                .ipiv = {1},
                .b = {8.0},
                .x = {0.0},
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

static void call_dgesex(dgesex_case_t *tc) {
        dgesex_(&tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->b, &tc->ldb, tc->x,
                        &tc->ldx, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm, tc->err_bnds_comp, &tc->nparams, tc->params,
                        tc->work, tc->iwork, &tc->info);
}

static void test_dgesex_basic(void) {
        TEST_SUITE("dgesex_ basic");

        TEST_CASE("Rejects invalid TRANS");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.trans = 'Q';
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, -1, "dgesex_ rejects unsupported TRANS");
        }

        TEST_CASE("Rejects negative N");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.n = -1;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, -2, "dgesex_ rejects negative N");
        }

        TEST_CASE("Rejects negative NRHS");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.nrhs = -1;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, -3, "dgesex_ rejects negative NRHS");
        }

        TEST_CASE("Rejects short LDA");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.lda = 0;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, -5, "dgesex_ rejects short LDA");
        }

        TEST_CASE("Rejects short LDAF");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.ldaf = 0;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, -7, "dgesex_ rejects short LDAF");
        }

        TEST_CASE("Rejects short LDB");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.ldb = 0;
                tc.x[0] = 123.0;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, -9, "dgesex_ rejects short LDB");
                ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dgesex_ leaves X unchanged on LDB error");
        }

        TEST_CASE("Rejects short LDX");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.ldx = 0;
                tc.x[0] = -77.0;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, -11, "dgesex_ rejects short LDX");
                ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dgesex_ leaves X unchanged on LDX error");
        }

        TEST_CASE("Zero-size input preserves BERR");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.n = 0;
                tc.nrhs = 0;
                tc.lda = 0;
                tc.ldaf = 0;
                tc.ldb = 0;
                tc.ldx = 0;
                tc.berr[0] = 7.0;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, 0, "dgesex_ zero-size succeeds");
                ASSERT_EQ_DBL(tc.berr[0], 7.0, 0.0, "dgesex_ zero-size preserves BERR");
        }

        TEST_CASE("Refines a pre-factored 1x1 system exactly");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, 0, "dgesex_ returns success");
                ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dgesex_ solves the 1x1 system");
                ASSERT_TRUE(tc.berr[0] >= 0.0, "dgesex_ reports a nonnegative backward error estimate");
                ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "dgesex_ reports a nonnegative normwise error bound");
                ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "dgesex_ reports a nonnegative componentwise error bound");
        }

        TEST_CASE("Reports a singular pre-factorized 1x1 system");
        {
                dgesex_case_t tc;

                init_valid_dgesex_case(&tc);
                tc.af[0] = 0.0;
                tc.b[0] = 1.0;
                call_dgesex(&tc);

                ASSERT_EQ_INT(tc.info, 1, "dgesex_ reports the singular pivot");
        }
}

int main(void) {
    srand(42);
    test_dgesex_basic();
    print_test_summary("dgesex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
