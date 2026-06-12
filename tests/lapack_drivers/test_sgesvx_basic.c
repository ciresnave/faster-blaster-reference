/* Deterministic tests for sgesvx_. */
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
    float ferr[1];
    float berr[1];
    float work[4];
    int iwork[1];
    int info;
} sgesvx_case_t;

static void init_valid_sgesvx_case(sgesvx_case_t *tc) {
    *tc = (sgesvx_case_t){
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
        .ferr = {0.0F},
        .berr = {0.0F},
        .work = {0.0F, 0.0F, 0.0F, 0.0F},
        .iwork = {0},
        .info = -1,
    };
}

static void call_sgesvx(sgesvx_case_t *tc) {
    sgesvx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
            tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->ferr, tc->berr, tc->work, tc->iwork, &tc->info);
}

static void test_sgesvx_basic(void) {
    TEST_SUITE("sgesvx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.fact = 'Q';
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "sgesvx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.trans = 'Q';
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "sgesvx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.n = -1;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "sgesvx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.nrhs = -1;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "sgesvx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.lda = 0;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "sgesvx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.ldaf = 0;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "sgesvx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "sgesvx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0F;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "sgesvx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0F;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "sgesvx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0F;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "sgesvx_ rejects short LDB");
        ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "sgesvx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0F;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "sgesvx_ rejects short LDX");
        ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "sgesvx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return sets default EQUED and RCOND");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0F;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "sgesvx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "sgesvx_ quick return resets EQUED");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "sgesvx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "sgesvx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "sgesvx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "sgesvx_ stores a 1-based pivot index");
        ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-5F, "sgesvx_ solves the 1x1 system");
        ASSERT_TRUE(tc.rcond > 0.0F, "sgesvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.ferr[0] >= 0.0F, "sgesvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0F, "sgesvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        sgesvx_case_t tc;

        init_valid_sgesvx_case(&tc);
        tc.a[0] = 0.0F;
        tc.b[0] = 1.0F;
        call_sgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "sgesvx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_sgesvx_basic();
    print_test_summary("sgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
