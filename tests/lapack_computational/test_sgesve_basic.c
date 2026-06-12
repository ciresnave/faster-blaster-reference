/* Deterministic tests for sgesve_. */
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
        float a[1];
        float af[1];
        int ipiv[1];
        float b[1];
        float x[1];
        float rcond;
        float berr[1];
        int n_err_bnds;
        float err_bnds_norm[1];
        float err_bnds_comp[1];
        int nparams;
        float params[1];
        float work[4];
        int iwork[1];
        int info;
} sgesve_case_t;

extern void sgesve_(char *fact, char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                                        float *b, int *ldb, float *x, int *ldx, float *rcond, float *berr, int *n_err_bnds,
                                        float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work,
                                        int *iwork, int *info);

static void init_valid_sgesve_case(sgesve_case_t *tc) {
        *tc = (sgesve_case_t){
                .fact = 'N',
                .trans = 'N',
                .n = 1,
                .nrhs = 1,
                .lda = 1,
                .ldaf = 1,
                .ldb = 1,
                .ldx = 1,
                .a = {4.0F},
                .af = {0.0F},
                .ipiv = {0},
                .b = {8.0F},
                .x = {0.0F},
                .rcond = 0.0F,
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

static void call_sgesve(sgesve_case_t *tc) {
        sgesve_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->b, &tc->ldb,
                        tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm, tc->err_bnds_comp,
                        &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_sgesve_basic(void) {
        TEST_SUITE("sgesve_ basic");

        TEST_CASE("Rejects invalid FACT");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.fact = 'Q';
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -1, "sgesve_ rejects unsupported FACT");
        }

        TEST_CASE("Rejects invalid TRANS");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.trans = 'Q';
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -2, "sgesve_ rejects unsupported TRANS");
        }

        TEST_CASE("Rejects negative N");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.n = -1;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -3, "sgesve_ rejects negative N");
        }

        TEST_CASE("Rejects negative NRHS");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.nrhs = -1;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -4, "sgesve_ rejects negative NRHS");
        }

        TEST_CASE("Rejects short LDA");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.lda = 0;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -6, "sgesve_ rejects short LDA");
        }

        TEST_CASE("Rejects short LDAF");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.ldaf = 0;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -8, "sgesve_ rejects short LDAF");
        }

        TEST_CASE("Rejects short LDB");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.ldb = 0;
                tc.x[0] = 123.0F;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -10, "sgesve_ rejects short LDB");
                ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "sgesve_ leaves X unchanged on LDB error");
        }

        TEST_CASE("Rejects short LDX");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.ldx = 0;
                tc.x[0] = -77.0F;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, -12, "sgesve_ rejects short LDX");
                ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "sgesve_ leaves X unchanged on LDX error");
        }

        TEST_CASE("Quick return reports unit RCOND and preserves BERR");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.fact = 'E';
                tc.trans = 'C';
                tc.n = 0;
                tc.nrhs = 0;
                tc.lda = 0;
                tc.ldaf = 0;
                tc.ldb = 0;
                tc.ldx = 0;
                tc.rcond = -1.0F;
                tc.berr[0] = 7.0F;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, 0, "sgesve_ quick return succeeds");
                ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "sgesve_ quick return reports unit RCOND");
                ASSERT_EQ_FLT(tc.berr[0], 7.0F, 0.0F, "sgesve_ quick return preserves BERR");
        }

        TEST_CASE("Solves a 1x1 system exactly");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, 0, "sgesve_ returns success");
                ASSERT_EQ_INT(tc.ipiv[0], 1, "sgesve_ stores a 1-based pivot index");
                ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-5F, "sgesve_ solves the 1x1 system");
                ASSERT_TRUE(tc.rcond > 0.0F, "sgesve_ reports a positive reciprocal condition estimate");
                ASSERT_TRUE(tc.berr[0] >= 0.0F, "sgesve_ reports a nonnegative backward error estimate");
                ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "sgesve_ reports a nonnegative normwise error bound");
                ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "sgesve_ reports a nonnegative componentwise error bound");
        }

        TEST_CASE("Detects a singular 1x1 system");
        {
                sgesve_case_t tc;

                init_valid_sgesve_case(&tc);
                tc.a[0] = 0.0F;
                tc.b[0] = 1.0F;
                call_sgesve(&tc);

                ASSERT_EQ_INT(tc.info, 1, "sgesve_ reports the singular pivot");
        }
}

int main(void) {
    srand(42);
    test_sgesve_basic();
    print_test_summary("sgesve_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
