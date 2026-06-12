/* Deterministic tests for dgesve_. */
#include "../test_common.h"
#include <blas_reference.h>

typedef struct {
        char fact;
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
        double rcond;
        double berr[1];
        int n_err_bnds;
        double err_bnds_norm[1];
        double err_bnds_comp[1];
        int nparams;
        double params[1];
        double work[4];
        int iwork[1];
        int info;
} dgesve_case_t;

extern void dgesve_(char *fact, char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                                        int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *berr,
                                        int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params,
                                        double *work, int *iwork, int *info);

static void init_valid_dgesve_case(dgesve_case_t *tc) {
        *tc = (dgesve_case_t){
                .fact = 'N',
                .trans = 'N',
                .n = 1,
                .nrhs = 1,
                .lda = 1,
                .ldaf = 1,
                .ldb = 1,
                .ldx = 1,
                .a = {4.0},
                .af = {0.0},
                .ipiv = {0},
                .b = {8.0},
                .x = {0.0},
                .rcond = 0.0,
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

static void call_dgesve(dgesve_case_t *tc) {
        dgesve_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->b, &tc->ldb,
                        tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm, tc->err_bnds_comp,
                        &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_dgesve_basic(void) {
        TEST_SUITE("dgesve_ basic");

        TEST_CASE("Rejects invalid FACT");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.fact = 'Q';
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -1, "dgesve_ rejects unsupported FACT");
        }

        TEST_CASE("Rejects invalid TRANS");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.trans = 'Q';
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -2, "dgesve_ rejects unsupported TRANS");
        }

        TEST_CASE("Rejects negative N");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.n = -1;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -3, "dgesve_ rejects negative N");
        }

        TEST_CASE("Rejects negative NRHS");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.nrhs = -1;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -4, "dgesve_ rejects negative NRHS");
        }

        TEST_CASE("Rejects short LDA");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.lda = 0;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -6, "dgesve_ rejects short LDA");
        }

        TEST_CASE("Rejects short LDAF");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.ldaf = 0;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -8, "dgesve_ rejects short LDAF");
        }

        TEST_CASE("Rejects short LDB");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.ldb = 0;
                tc.x[0] = 123.0;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -10, "dgesve_ rejects short LDB");
                ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dgesve_ leaves X unchanged on LDB error");
        }

        TEST_CASE("Rejects short LDX");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.ldx = 0;
                tc.x[0] = -77.0;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, -12, "dgesve_ rejects short LDX");
                ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dgesve_ leaves X unchanged on LDX error");
        }

        TEST_CASE("Quick return reports unit RCOND and preserves BERR");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.fact = 'E';
                tc.trans = 'C';
                tc.n = 0;
                tc.nrhs = 0;
                tc.lda = 0;
                tc.ldaf = 0;
                tc.ldb = 0;
                tc.ldx = 0;
                tc.rcond = -1.0;
                tc.berr[0] = 7.0;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, 0, "dgesve_ quick return succeeds");
                ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "dgesve_ quick return reports unit RCOND");
                ASSERT_EQ_DBL(tc.berr[0], 7.0, 0.0, "dgesve_ quick return preserves BERR");
        }

        TEST_CASE("Solves a 1x1 system exactly");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, 0, "dgesve_ returns success");
                ASSERT_EQ_INT(tc.ipiv[0], 1, "dgesve_ stores a 1-based pivot index");
                ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dgesve_ solves the 1x1 system");
                ASSERT_TRUE(tc.rcond > 0.0, "dgesve_ reports a positive reciprocal condition estimate");
                ASSERT_TRUE(tc.berr[0] >= 0.0, "dgesve_ reports a nonnegative backward error estimate");
                ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "dgesve_ reports a nonnegative normwise error bound");
                ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "dgesve_ reports a nonnegative componentwise error bound");
        }

        TEST_CASE("Detects a singular 1x1 system");
        {
                dgesve_case_t tc;

                init_valid_dgesve_case(&tc);
                tc.a[0] = 0.0;
                tc.b[0] = 1.0;
                call_dgesve(&tc);

                ASSERT_EQ_INT(tc.info, 1, "dgesve_ reports the singular pivot");
        }
}

int main(void) {
    srand(42);
    test_dgesve_basic();
    print_test_summary("dgesve_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
