/* Deterministic tests for sgefsx_. */
#include "../test_common.h"
#include <blas_reference.h>

extern void sgefsx_(char *fact, char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                    char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond,
                    float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);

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
        float a[1];
        float af[1];
        int ipiv[1];
        float r[1];
        float c[1];
        float b[1];
        float x[1];
        float rcond;
        float ferr[1];
        float berr[1];
        float work[4];
        int iwork[1];
        int info;
} sgefsx_case_t;

static void init_valid_sgefsx_case(sgefsx_case_t *tc) {
        *tc = (sgefsx_case_t){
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
                .a = {4.0F},
                .af = {0.0F},
                .ipiv = {0},
                .r = {1.0F},
                .c = {1.0F},
                .b = {8.0F},
                .x = {0.0F},
                .rcond = 0.0F,
                .ferr = {0.0F},
                .berr = {0.0F},
                .work = {0.0F, 0.0F, 0.0F, 0.0F},
                .iwork = {0},
                .info = -1,
        };
}

static void call_sgefsx(sgefsx_case_t *tc) {
        sgefsx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
                         tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->ferr, tc->berr, tc->work, &tc->lwork,
                         tc->iwork, &tc->info);
}

static void test_sgefsx_basic(void) {
        TEST_SUITE("sgefsx_ basic");

        TEST_CASE("Rejects invalid FACT");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.fact = 'Q';
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -1, "sgefsx_ rejects unsupported FACT");
        }

        TEST_CASE("Rejects invalid TRANS");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.trans = 'Q';
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -2, "sgefsx_ rejects unsupported TRANS");
        }

        TEST_CASE("Rejects negative N");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.n = -1;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -3, "sgefsx_ rejects negative N");
        }

        TEST_CASE("Rejects negative NRHS");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.nrhs = -1;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -4, "sgefsx_ rejects negative NRHS");
        }

        TEST_CASE("Rejects short LDA");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.lda = 0;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -6, "sgefsx_ rejects short LDA");
        }

        TEST_CASE("Rejects short LDAF");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.ldaf = 0;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -8, "sgefsx_ rejects short LDAF");
        }

        TEST_CASE("Rejects invalid EQUED for pre-factored input");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.fact = 'F';
                tc.equed = 'Q';
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -10, "sgefsx_ rejects unsupported EQUED");
        }

        TEST_CASE("Rejects nonpositive row scale factors");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.fact = 'F';
                tc.equed = 'R';
                tc.r[0] = 0.0F;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -11, "sgefsx_ rejects nonpositive row scaling");
        }

        TEST_CASE("Rejects nonpositive column scale factors");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.fact = 'F';
                tc.equed = 'C';
                tc.c[0] = 0.0F;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -12, "sgefsx_ rejects nonpositive column scaling");
        }

        TEST_CASE("Rejects short LDB");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.ldb = 0;
                tc.x[0] = 123.0F;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -14, "sgefsx_ rejects short LDB");
                ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "sgefsx_ leaves X unchanged on LDB error");
        }

        TEST_CASE("Rejects short LDX");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.ldx = 0;
                tc.x[0] = -77.0F;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, -16, "sgefsx_ rejects short LDX");
                ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "sgefsx_ leaves X unchanged on LDX error");
        }

        TEST_CASE("Quick return sets default EQUED and RCOND");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.n = 0;
                tc.nrhs = 0;
                tc.equed = '?';
                tc.rcond = -1.0F;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, 0, "sgefsx_ quick return succeeds");
                ASSERT_TRUE(tc.equed == 'N', "sgefsx_ quick return resets EQUED");
                ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "sgefsx_ quick return reports unit RCOND");
        }

        TEST_CASE("Solves a 1x1 system exactly");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, 0, "sgefsx_ returns success");
                ASSERT_TRUE(tc.equed == 'N', "sgefsx_ leaves EQUED as N without equilibration");
                ASSERT_EQ_INT(tc.ipiv[0], 1, "sgefsx_ stores a 1-based pivot index");
                ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-5F, "sgefsx_ solves the 1x1 system");
                ASSERT_TRUE(tc.rcond > 0.0F, "sgefsx_ reports a positive reciprocal condition estimate");
                ASSERT_TRUE(tc.ferr[0] >= 0.0F, "sgefsx_ reports a nonnegative forward error estimate");
                ASSERT_TRUE(tc.berr[0] >= 0.0F, "sgefsx_ reports a nonnegative backward error estimate");
        }

        TEST_CASE("Detects a singular 1x1 system");
        {
                sgefsx_case_t tc;

                init_valid_sgefsx_case(&tc);
                tc.a[0] = 0.0F;
                tc.b[0] = 1.0F;
                call_sgefsx(&tc);

                ASSERT_EQ_INT(tc.info, 1, "sgefsx_ reports the singular pivot");
        }
}

int main(void) {
    srand(42);
    test_sgefsx_basic();
    print_test_summary("sgefsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
