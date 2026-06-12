/* Deterministic tests for dgefsx_. */
#include "../test_common.h"
#include <blas_reference.h>

extern void dgefsx_(char *fact, char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                    int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx,
                    double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *info);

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
        int lwork;
        double a[1];
        double af[1];
        int ipiv[1];
        double r[1];
        double c[1];
        double b[1];
        double x[1];
        double rcond;
        double ferr[1];
        double berr[1];
        double work[4];
        int iwork[1];
        int info;
} dgefsx_case_t;

static void init_valid_dgefsx_case(dgefsx_case_t *tc) {
        *tc = (dgefsx_case_t){
                .fact = 'N',
                .trans = 'N',
                .equed = 'N',
                .n = 1,
                .nrhs = 1,
                .lda = 1,
                .ldaf = 1,
                .ldb = 1,
                .ldx = 1,
                .lwork = 4,
                .a = {4.0},
                .af = {0.0},
                .ipiv = {0},
                .r = {1.0},
                .c = {1.0},
                .b = {8.0},
                .x = {0.0},
                .rcond = 0.0,
                .ferr = {0.0},
                .berr = {0.0},
                .work = {0.0, 0.0, 0.0, 0.0},
                .iwork = {0},
                .info = -1,
        };
}

static void call_dgefsx(dgefsx_case_t *tc) {
        dgefsx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
                         tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->ferr, tc->berr, tc->work, &tc->lwork,
                         tc->iwork, &tc->info);
}

static void test_dgefsx_basic(void) {
        TEST_SUITE("dgefsx_ basic");

        TEST_CASE("Rejects invalid FACT");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.fact = 'Q';
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -1, "dgefsx_ rejects unsupported FACT");
        }

        TEST_CASE("Rejects invalid TRANS");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.trans = 'Q';
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -2, "dgefsx_ rejects unsupported TRANS");
        }

        TEST_CASE("Rejects negative N");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.n = -1;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -3, "dgefsx_ rejects negative N");
        }

        TEST_CASE("Rejects negative NRHS");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.nrhs = -1;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -4, "dgefsx_ rejects negative NRHS");
        }

        TEST_CASE("Rejects short LDA");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.lda = 0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -6, "dgefsx_ rejects short LDA");
        }

        TEST_CASE("Rejects short LDAF");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.ldaf = 0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -8, "dgefsx_ rejects short LDAF");
        }

        TEST_CASE("Rejects invalid EQUED for pre-factored input");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.fact = 'F';
                tc.equed = 'Q';
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -10, "dgefsx_ rejects unsupported EQUED");
        }

        TEST_CASE("Rejects nonpositive row scale factors");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.fact = 'F';
                tc.equed = 'R';
                tc.r[0] = 0.0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -11, "dgefsx_ rejects nonpositive row scaling");
        }

        TEST_CASE("Rejects nonpositive column scale factors");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.fact = 'F';
                tc.equed = 'C';
                tc.c[0] = 0.0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -12, "dgefsx_ rejects nonpositive column scaling");
        }

        TEST_CASE("Rejects short LDB");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.ldb = 0;
                tc.x[0] = 123.0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -14, "dgefsx_ rejects short LDB");
                ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dgefsx_ leaves X unchanged on LDB error");
        }

        TEST_CASE("Rejects short LDX");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.ldx = 0;
                tc.x[0] = -77.0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -16, "dgefsx_ rejects short LDX");
                ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dgefsx_ leaves X unchanged on LDX error");
        }

        TEST_CASE("Quick return sets default EQUED and RCOND");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.n = 0;
                tc.nrhs = 0;
                tc.equed = '?';
                tc.rcond = -1.0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, 0, "dgefsx_ quick return succeeds");
                ASSERT_TRUE(tc.equed == 'N', "dgefsx_ quick return resets EQUED");
                ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "dgefsx_ quick return reports unit RCOND");
        }

        TEST_CASE("Solves a 1x1 system exactly");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, 0, "dgefsx_ returns success");
                ASSERT_TRUE(tc.equed == 'N', "dgefsx_ leaves EQUED as N without equilibration");
                ASSERT_EQ_INT(tc.ipiv[0], 1, "dgefsx_ stores a 1-based pivot index");
                ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dgefsx_ solves the 1x1 system");
                ASSERT_TRUE(tc.rcond > 0.0, "dgefsx_ reports a positive reciprocal condition estimate");
                ASSERT_TRUE(tc.ferr[0] >= 0.0, "dgefsx_ reports a nonnegative forward error estimate");
                ASSERT_TRUE(tc.berr[0] >= 0.0, "dgefsx_ reports a nonnegative backward error estimate");
        }

        TEST_CASE("Detects a singular 1x1 system");
        {
                dgefsx_case_t tc;

                init_valid_dgefsx_case(&tc);
                tc.a[0] = 0.0;
                tc.b[0] = 1.0;
                call_dgefsx(&tc);

                ASSERT_EQ_INT(tc.info, 1, "dgefsx_ reports the singular pivot");
        }
}

int main(void) {
    srand(42);
    test_dgefsx_basic();
    print_test_summary("dgefsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
