/* Deterministic tests for dgesvx_. */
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
    double ferr[1];
    double berr[1];
    double work[4];
    int iwork[1];
    int info;
} dgesvx_case_t;

static void init_valid_dgesvx_case(dgesvx_case_t *tc) {
    *tc = (dgesvx_case_t){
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
        .ferr = {0.0},
        .berr = {0.0},
        .work = {0.0, 0.0, 0.0, 0.0},
        .iwork = {0},
        .info = -1,
    };
}

static void call_dgesvx(dgesvx_case_t *tc) {
    dgesvx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
            tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->ferr, tc->berr, tc->work, tc->iwork, &tc->info);
}

static void test_dgesvx_basic(void) {
    TEST_SUITE("dgesvx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.fact = 'Q';
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "dgesvx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.trans = 'Q';
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "dgesvx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.n = -1;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "dgesvx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.nrhs = -1;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "dgesvx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.lda = 0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "dgesvx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.ldaf = 0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "dgesvx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "dgesvx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "dgesvx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "dgesvx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "dgesvx_ rejects short LDB");
        ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dgesvx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "dgesvx_ rejects short LDX");
        ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dgesvx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return sets default EQUED and RCOND");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dgesvx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "dgesvx_ quick return resets EQUED");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "dgesvx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dgesvx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "dgesvx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "dgesvx_ stores a 1-based pivot index");
        ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dgesvx_ solves the 1x1 system");
        ASSERT_TRUE(tc.rcond > 0.0, "dgesvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.ferr[0] >= 0.0, "dgesvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0, "dgesvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        dgesvx_case_t tc;

        init_valid_dgesvx_case(&tc);
        tc.a[0] = 0.0;
        tc.b[0] = 1.0;
        call_dgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "dgesvx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_dgesvx_basic();
    print_test_summary("dgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
