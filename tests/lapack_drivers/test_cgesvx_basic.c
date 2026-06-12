/* Deterministic tests for cgesvx_. */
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
    float _Complex a[1];
    float _Complex af[1];
    int ipiv[1];
    float r[1];
    float c[1];
    float _Complex b[1];
    float _Complex x[1];
    float rcond;
    float ferr[1];
    float berr[1];
    float _Complex work[4];
    float rwork[4];
    int info;
} cgesvx_case_t;

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void init_valid_cgesvx_case(cgesvx_case_t *tc) {
    *tc = (cgesvx_case_t){
        .fact = 'N',
        .trans = 'N',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {0.0F},
        .af = {0.0F},
        .ipiv = {0},
        .r = {1.0F},
        .c = {1.0F},
        .b = {0.0F},
        .x = {0.0F},
        .rcond = 0.0F,
        .ferr = {0.0F},
        .berr = {0.0F},
        .work = {0.0F, 0.0F, 0.0F, 0.0F},
        .rwork = {0.0F, 0.0F, 0.0F, 0.0F},
        .info = -1,
    };
    tc->a[0] = make_complex_float(4.0F, 0.0F);
    tc->af[0] = make_complex_float(0.0F, 0.0F);
    tc->b[0] = make_complex_float(8.0F, 0.0F);
    tc->x[0] = make_complex_float(0.0F, 0.0F);
    tc->work[0] = make_complex_float(0.0F, 0.0F);
    tc->work[1] = make_complex_float(0.0F, 0.0F);
    tc->work[2] = make_complex_float(0.0F, 0.0F);
    tc->work[3] = make_complex_float(0.0F, 0.0F);
}

static void call_cgesvx(cgesvx_case_t *tc) {
    cgesvx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
            tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->ferr, tc->berr, tc->work, tc->rwork, &tc->info);
}

static void test_cgesvx_basic(void) {
    TEST_SUITE("cgesvx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.fact = 'Q';
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "cgesvx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.trans = 'Q';
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "cgesvx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.n = -1;
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "cgesvx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.nrhs = -1;
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "cgesvx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.lda = 0;
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "cgesvx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.ldaf = 0;
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "cgesvx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "cgesvx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0F;
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "cgesvx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0F;
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "cgesvx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_complex_float(123.0F, -7.0F);
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "cgesvx_ rejects short LDB");
        ASSERT_EQ_FLT(__real__ tc.x[0], 123.0F, 0.0F, "cgesvx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_FLT(__imag__ tc.x[0], -7.0F, 0.0F, "cgesvx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_complex_float(-77.0F, 5.0F);
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "cgesvx_ rejects short LDX");
        ASSERT_EQ_FLT(__real__ tc.x[0], -77.0F, 0.0F, "cgesvx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_FLT(__imag__ tc.x[0], 5.0F, 0.0F, "cgesvx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return sets default EQUED and RCOND");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0F;
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cgesvx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "cgesvx_ quick return resets EQUED");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "cgesvx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cgesvx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "cgesvx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "cgesvx_ stores a 1-based pivot index");
        ASSERT_EQ_FLT(__real__ tc.x[0], 2.0F, 1.0e-5F, "cgesvx_ solves the 1x1 system real part");
        ASSERT_EQ_FLT(__imag__ tc.x[0], 0.0F, 1.0e-6F, "cgesvx_ solves the 1x1 system imaginary part");
        ASSERT_TRUE(tc.rcond > 0.0F, "cgesvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.ferr[0] >= 0.0F, "cgesvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0F, "cgesvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        cgesvx_case_t tc;

        init_valid_cgesvx_case(&tc);
        tc.a[0] = make_complex_float(0.0F, 0.0F);
        tc.b[0] = make_complex_float(1.0F, 0.0F);
        call_cgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "cgesvx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_cgesvx_basic();
    print_test_summary("cgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
